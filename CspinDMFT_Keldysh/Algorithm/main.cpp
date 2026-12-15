#include "main_header.h"
#include <mpi.h>
#include <optional>

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,ranks=1; MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    const ps::ParameterSpace parameters(argc,argv,ranks,rank);
    tmm::DerivedTimeMeasure clock(rank);
    const Model model=mfm::read_model(parameters);
    print::print_R0(rank,parameters.create_essentials_string(model));
    rtd::RunTimeData runtime(parameters,model);
    MatsubaraCorrelations preparation_correlations=func::generate_initial_correlations(model,parameters);
    ClusterMagnetization preparation_magnetization=func::generate_initial_magnetization(model,parameters);
    auto next_preparation_correlations=preparation_correlations;
    auto next_preparation_magnetization=preparation_magnetization;
    clock.measure("initialization");
    while(runtime.preparation.termination.empty()) {
        const bool pcn=parameters.preparation_sampling_strategy=="pcn";
        clock.new_iteration();
        print::print_R0(rank,"\n--- Matsubara iteration "
            +std::to_string(runtime.preparation.num_Iterations+1)+" ---\n");
        const size_t samples=parameters.num_PreparationSamplesPerCore;
        // Construct the current field law before drawing any trajectories.
        Sampler sampler(mfm::covariance_source(model,parameters,
            preparation_correlations,preparation_magnetization,parameters.preparation_layout),
            parameters.takagi_tolerance,parameters.check_gaussian_reconstruction);
        const auto mean=parameters.uses_harmonic_bath()?std::vector<C>(model.operators.size()):mfm::mean_field(model,preparation_magnetization);
        std::seed_seq seed{static_cast<unsigned>(parameters.generated_seed),static_cast<unsigned>(parameters.generated_seed>>32),
            static_cast<unsigned>(rank),static_cast<unsigned>(runtime.preparation.num_Iterations),0u};
        std::mt19937 engine(seed);
        clock.measure("Matsubara field distribution");
        std::unique_ptr<func::MatsubaraPCNChain> chain;
        if(pcn) {
            chain=std::make_unique<func::MatsubaraPCNChain>(model,parameters,sampler,mean,engine);
            for(size_t burn=0;burn<parameters.mh_burn_in;++burn) chain->step();
            chain->reset_statistics();
        }
        func::initialize_sampling(next_preparation_correlations,next_preparation_magnetization,runtime.preparation,
            samples,parameters.num_blocks,pcn);
        timing::DurationEstimator progress(rank,pcn?"pCN simulation":"Monte-Carlo simulation",
            {samples},{"sampling"},true);
        std::vector<Sampler::ContourFieldSample> batch;
        std::optional<func::PreparationSample> sample;
        for(size_t index=0;index<samples;++index) {
            const double sample_start=MPI_Wtime();
            if(pcn) {
                if(chain->step() || !sample) sample=chain->measure_preparation();
            } else {
                if(index%parameters.num_SamplesPerSet==0)
                    batch=sampler.draw_contour_batch(engine,std::min(parameters.num_SamplesPerSet,samples-index));
                const auto field=std::move(batch[index%parameters.num_SamplesPerSet].edge_field);
                sample=func::measure<MatsubaraCorrelations>(model,parameters,parameters.preparation_layout,
                    field,mean);
            }
            const double normalization=pcn?1./chain->weight():1.;
            func::accumulate_sample(next_preparation_correlations,next_preparation_magnetization,*sample,normalization);
            func::record_sample_statistics(runtime.preparation,*sample,normalization);
            progress.obtain(timing::DurationQuantity{"sampling",MPI_Wtime()-sample_start});
        }
        clock.measure("Matsubara sampling");
        // Reduce paired numerator/partition sums and estimate their errors.
        func::reduce_and_normalize(next_preparation_correlations,next_preparation_magnetization,runtime.preparation,ranks);
        runtime.preparation.factorization_error=sampler.reconstruction_error();
        runtime.preparation.latent_dimension=sampler.latent_dimension();
        runtime.preparation.largest_factorization_dimension=sampler.largest_factorization_dimension();
        double rates[2]{pcn?chain->acceptance_rate():0.,pcn?chain->zero_modulus_rejection_rate():0.};
        MPI_Allreduce(MPI_IN_PLACE,rates,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        runtime.preparation.acceptance_rate=rates[0]/double(ranks);
        runtime.preparation.zero_modulus_rejection_rate=rates[1]/double(ranks);
        clock.measure("MPI communication");
        runtime.record(parameters,model,preparation_correlations,preparation_magnetization,
            next_preparation_correlations,next_preparation_magnetization,rank);
        std::swap(preparation_correlations,next_preparation_correlations);
        std::swap(preparation_magnetization,next_preparation_magnetization);
        clock.measure("iteration-step finalization");
        clock.finish_iteration(true);
    }
    clock.finish_stage(true);
    if(runtime.preparation.termination=="by iteration limit" || runtime.preparation.termination=="by hand") {
        stoc::HDF5_Storage storage(rank,parameters,runtime.preparation.termination,"__preparation_failed");
        storage.store_main(parameters,model,runtime,preparation_correlations,preparation_magnetization);
        storage.store_preparation(parameters,model,runtime,preparation_correlations,preparation_magnetization);
        clock.measure("storing"); clock.stop(); storage.store_time(clock); storage.finalize();
        print::print_R0(rank,"Matsubara preparation did not converge; real-time stage was not started.\n");
        MPI_Finalize(); return 2;
    }
    ContourCorrelations correlations(parameters.num_RealTimeSteps+1,model.sites,parameters.num_TimeSteps+1,parameters.correlation_symmetry_type,model.correlation_categories);
    TimeMagnetization magnetization(parameters.num_RealTimeSteps+1,model.sites,parameters.correlation_symmetry_type);
    func::seed_from_preparation(preparation_correlations,preparation_magnetization,correlations,magnetization);
    auto next_correlations=correlations;
    auto next_magnetization=magnetization;
    const bool pcn=parameters.sampling_strategy=="pcn";
    print::print_R0(rank,std::string{"\nMatsubara preparation frozen. Starting "}
        +(pcn?"joint-Takagi Matsubara pCN":parameters.interval_count?"interval-averaged Takagi":"joint-Takagi")
        +" mixed/real-time iteration.\n");
    while(runtime.real_time.termination.empty()) {
        clock.new_iteration();
        print::print_R0(rank,"\n--- Mixed/real-time iteration "
            +std::to_string(runtime.real_time.num_Iterations+1)+" ---\n");
        func::constrain_feedback(correlations,magnetization,preparation_correlations,preparation_magnetization,parameters);
        const size_t samples=parameters.real_time_groups_per_core();
        // Construct the current field law before drawing any trajectories.
        const auto& layout=parameters.real_time_layout;
        const auto covariance=mfm::covariance_source(model,parameters,correlations,magnetization,layout);
        std::unique_ptr<Sampler> sampler;
        std::unique_ptr<spinDMFT::Functions::IntervalGaussianSampler> interval_sampler;
        if(parameters.interval_count)
            interval_sampler=std::make_unique<spinDMFT::Functions::IntervalGaussianSampler>(
                covariance,layout.ni,parameters.num_RealTimeSteps,parameters.real_time_substeps,
                layout.components,parameters.interval_count,parameters.interval_lambda,
                parameters.takagi_tolerance,parameters.check_gaussian_reconstruction);
        else
            sampler=std::make_unique<Sampler>(covariance,layout.ni*layout.components,
                layout.intervals*layout.components,parameters.takagi_tolerance,
                parameters.check_gaussian_reconstruction);
        const auto mean=parameters.uses_harmonic_bath()?std::vector<C>((parameters.num_RealTimeSteps+1)*model.operators.size()):mfm::mean_field(model,magnetization);
        std::seed_seq seed{static_cast<unsigned>(parameters.generated_seed),static_cast<unsigned>(parameters.generated_seed>>32),
            static_cast<unsigned>(rank),static_cast<unsigned>(runtime.real_time.num_Iterations),1u};
        std::mt19937 engine(seed);
        clock.measure("joint field distribution");
        std::unique_ptr<func::MatsubaraPCNChain> chain;
        if(pcn) {
            chain=std::make_unique<func::MatsubaraPCNChain>(model,parameters,*sampler,mean,engine);
            for(size_t burn=0;burn<parameters.mh_burn_in;++burn) chain->step();
            chain->reset_statistics();
        }
        func::initialize_sampling(next_correlations,next_magnetization,runtime.real_time,samples,parameters.num_blocks,pcn);
        timing::DurationEstimator progress(rank,pcn?"pCN simulation":"Monte-Carlo simulation",
            {samples},{"sampling"},true);
        std::vector<Sampler::ContourFieldSample> batch;
        for(size_t index=0;index<samples;++index) {
            const double sample_start=MPI_Wtime();
            const auto sample=[&] {
                if(pcn) {
                    chain->step();
                    return chain->measure_real_time(parameters.real_time_layout,mean);
                }
                if(interval_sampler)
                    return func::measure_interval_group(model,parameters,
                        interval_sampler->draw_group(engine,parameters.interval_replicas),
                        interval_sampler->cuts(),mean);
                if(index%parameters.num_SamplesPerSet==0)
                    batch=sampler->draw_contour_batch(engine,std::min(parameters.num_SamplesPerSet,samples-index));
                const auto field=std::move(batch[index%parameters.num_SamplesPerSet].edge_field);
                return func::measure<ContourCorrelations>(model,parameters,parameters.real_time_layout,
                    field,mean);
            }();
            const double normalization=pcn?1./chain->weight():1.;
            func::accumulate_sample(next_correlations,next_magnetization,sample,normalization);
            func::record_sample_statistics(runtime.real_time,sample,normalization);
            progress.obtain(timing::DurationQuantity{"sampling",MPI_Wtime()-sample_start});
        }
        clock.measure("mixed real-time sampling");
        // Reduce paired numerator/partition sums and estimate their errors.
        func::reduce_and_normalize(next_correlations,next_magnetization,runtime.real_time,ranks);
        const auto record_factorization=[&](const auto& distribution) {
            runtime.real_time.factorization_error=distribution.reconstruction_error();
            runtime.real_time.latent_dimension=distribution.latent_dimension();
            runtime.real_time.largest_factorization_dimension=distribution.largest_factorization_dimension();
        };
        if(interval_sampler)record_factorization(*interval_sampler);
        else record_factorization(*sampler);
        double rates[2]{pcn?chain->acceptance_rate():0.,pcn?chain->zero_modulus_rejection_rate():0.};
        MPI_Allreduce(MPI_IN_PLACE,rates,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        runtime.real_time.acceptance_rate=rates[0]/double(ranks);
        runtime.real_time.zero_modulus_rejection_rate=rates[1]/double(ranks);
        clock.measure("MPI communication");
        if(!runtime.record(parameters,model,correlations,magnetization,next_correlations,next_magnetization,rank)) {
            std::swap(correlations,next_correlations);
            std::swap(magnetization,next_magnetization);
        }
        clock.measure("iteration-step finalization");
        clock.finish_iteration(false);
    }
    clock.finish_stage(false);
    stoc::HDF5_Storage storage(rank,parameters,runtime.real_time.termination);
    storage.store_main(parameters,model,runtime,next_correlations,next_magnetization);
    storage.store_preparation(parameters,model,runtime,preparation_correlations,preparation_magnetization);
    clock.measure("storing"); clock.stop(); storage.store_time(clock); storage.finalize();
    const auto& termination=runtime.real_time.termination;
    const int result=(termination=="by iteration limit" || termination==rtd::unstable_real_time_estimate)?3:0;
    MPI_Finalize(); return result;
}
