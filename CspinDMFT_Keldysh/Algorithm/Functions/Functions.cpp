#include "../main_header.h"

namespace CspinDMFT::Functions {
Matrix exponential( const Matrix& A )
{
    if( A.rows()!=A.columns() )
        throw std::invalid_argument("matrix exponential requires a square matrix");
    const size_t n=A.rows();
    if( n==0 ) return Matrix{};

    RealType norm_one{};
    for( size_t j=0;j<n;++j )
    {
        RealType column_sum{};
        for( size_t i=0;i<n;++i ) column_sum+=std::abs(A(i,j));
        norm_one=std::max(norm_one,column_sum);
    }
    constexpr RealType theta13=RealType{5.371920351148152};
    const int squarings=norm_one>theta13
        ?std::max(0,static_cast<int>(std::ceil(std::log2(norm_one/theta13)))):0;
    const RealType scale=std::ldexp(RealType{1.},squarings);
    const Matrix B=A/scale;
    const Matrix B2=B*B,B4=B2*B2,B6=B4*B2;
    const Matrix I=blaze::IdentityMatrix<ComplexType,blaze::rowMajor>(n);
    const std::array<RealType,14> c{
        RealType{64764752532480000.},RealType{32382376266240000.},
        RealType{7771770303897600.}, RealType{1187353796428800.},
        RealType{129060195264000.},  RealType{10559470521600.},
        RealType{670442572800.},     RealType{33522128640.},
        RealType{1323241920.},      RealType{40840800.},
        RealType{960960.},          RealType{16380.},
        RealType{182.},             RealType{1.}
    };
    const Matrix U=B*(B6*(c[13]*B6+c[11]*B4+c[9]*B2)
                       +c[7]*B6+c[5]*B4+c[3]*B2+c[1]*I);
    const Matrix V=B6*(c[12]*B6+c[10]*B4+c[8]*B2)
                    +c[6]*B6+c[4]*B4+c[2]*B2+c[0]*I;
    Matrix result=blaze::inv(V-U)*(V+U);
    for( int s=0;s<squarings;++s ) result=result*result;
    return result;
}

namespace {
C contract(const Matrix& a,const Matrix& b) {
    C sum{};
    for(size_t i=0;i<a.rows();++i) for(size_t j=0;j<a.columns();++j) sum+=a(i,j)*b(j,i);
    return sum;
}
}
template<class Correlations>
Correlations isolated_correlations_impl(const Model& model,const ParameterSpace& p,size_t nt) {
    Correlations result=make_correlations<Correlations>(nt,model.sites,p.num_TimeSteps+1,p.correlation_symmetry_type,model.correlation_categories);
    Matrix rho=exponential(-p.beta*model.hamiltonian);
    C z=blaze::trace(rho);
    std::vector<Matrix> left(result.imaginary_points),right(result.imaginary_points);
    for(size_t k=0;k<result.imaginary_points;++k) {
        const double tau=p.beta*double(k)/double(p.num_TimeSteps);
        left[k]=exponential(-(p.beta-tau)*model.hamiltonian);
        right[k]=exponential(-tau*model.hamiltonian);
    }
    for(size_t t=0;t<nt;++t) {
        Matrix u=exponential(C(0,-p.delta_real_t*double(t))*model.hamiltonian);
        Matrix v=exponential(C(0,p.delta_real_t*double(t))*model.hamiltonian);
        for(auto ij:result.categories) for(auto ab:result.directions) {
            const auto i=ij[0],j=ij[1];
            Matrix spin=v*model.operators[3*i+ab[0]]*u;
            for(size_t k=0;k<result.imaginary_points;++k) {
                Matrix insertion=left[k]*model.operators[3*j+ab[1]]*right[k];
                set_correlation(result,t,3*i+ab[0],3*j+ab[1],k,contract(insertion,spin)/z);
            }
        }
    }
    return result;
}
MatsubaraCorrelations generate_initial_correlations(const Model& model,const ParameterSpace& p) {
    if(p.init_corr_mode=="import") return import_initial_correlations(model,p);
    auto result=(p.init_diag_corr=="isolated" || p.init_nondiag_corr=="isolated")
        ?isolated_correlations_impl<MatsubaraCorrelations>(model,p,1)
        :make_correlations<MatsubaraCorrelations>(1,model.sites,p.num_TimeSteps+1,
            p.correlation_symmetry_type,model.correlation_categories);
    std::function<double(double)> diagonal=[](double) { return 0.; };
    std::function<double(double)> offdiagonal=[](double) { return 0.; };
    if(p.init_diag_corr!="zero" && p.init_diag_corr!="isolated")
        diagonal=Physics::DiagonalSpinCorrelation(p.init_diag_corr,p.beta,p.beta/p.correlation_periods).f;
    if(p.init_nondiag_corr=="sin") offdiagonal=Physics::NonDiagonalSpinCorrelation("sin",p.beta,p.beta/p.correlation_periods).f;
    for(auto ij:result.categories) for(auto ab:result.directions)
        for(size_t k=0;k<result.imaginary_points;++k) {
            const auto i=ij[0],j=ij[1];
            const double tau=p.beta*double(k)/double(p.num_TimeSteps),spin=model.spins[i];
            if(ab[0]==ab[1] && p.init_diag_corr!="isolated") result.set(3*i+ab[0],3*j+ab[1],k,i==j?spin*(spin+1.)/3.*diagonal(tau):0.);
            if(ab[0]!=ab[1] && p.init_nondiag_corr!="isolated") result.set(3*i+ab[0],3*j+ab[1],k,i==j?spin*(spin+1.)/3.*offdiagonal(tau):0.);
        }
    return result;
}
ClusterMagnetization isolated_magnetization_impl(const Model& model,const ParameterSpace& p) {
    ClusterMagnetization result(model.sites,p.correlation_symmetry_type);
    Matrix rho=exponential(-p.beta*model.hamiltonian);
    const C z=blaze::trace(rho);
    for(size_t i=0;i<model.sites;++i) for(size_t a:result.directions) result.set(3*i+a,contract(rho,model.operators[3*i+a])/z);
    return result;
}
ClusterMagnetization generate_initial_magnetization(const Model& model,const ParameterSpace& p) {
    auto result=p.init_corr_mode=="import"?import_initial_magnetization(model,p):isolated_magnetization_impl(model,p);
    if(p.initial_staggered_moment!=0. || p.initial_uniform_moment!=0.) {
        const size_t axis=std::string("xyz").find(p.initial_moment_axis);
        for(size_t i=0;i<model.sites;++i) {
            const double moment=p.initial_staggered_moment!=0.
                ?p.initial_sublattice_signs.at(i)*p.initial_staggered_moment:p.initial_uniform_moment;
            result.set(3*i+axis,result.m(3*i+axis)+moment);
        }
    }
    return result;
}
ContourCorrelations isolated_correlations(const Model& model,const ParameterSpace& p,size_t nt) {
    return isolated_correlations_impl<ContourCorrelations>(model,p,nt);
}
TimeMagnetization isolated_magnetization(const Model& model,const ParameterSpace& p,size_t nt) {
    const auto thermal=isolated_magnetization_impl(model,p);
    TimeMagnetization result(nt,model.sites,p.correlation_symmetry_type);
    for(size_t t=0;t<nt;++t) for(size_t i=0;i<model.sites;++i) for(size_t a:result.directions) result.set(t,3*i+a,thermal.m(3*i+a));
    return result;
}
C propagate_matsubara(const Model& model,const ParameterSpace& p,const Layout& l,
    const Field& field,const std::vector<C>& mean,MatsubaraPath* path) {
    const size_t nc=l.components,ni=l.ni,nt=l.intervals?p.num_RealTimeSteps+1:1;
    if(field.size()!=l.dimension() || mean.size()!=nt*nc) throw std::invalid_argument("measurement grid mismatch");
    auto imag_h=[&](double coordinate) {
        // Local four-knot interpolation of sampled Matsubara edge fields, as in staged CF4.
        size_t interval=static_cast<size_t>(std::floor(coordinate));
        size_t start=std::min(interval?interval-1:0,ni-4);
        Matrix h=model.hamiltonian;
        for(size_t a=0;a<nc;++a) {
            C v=mean[a];
            for(size_t j=0;j<4;++j) {
                double w=1;
                for(size_t k=0;k<4;++k) if(k!=j) w*=(coordinate-double(start+k))/(double(j)-double(k));
                v+=w*field[l.flat(Sector::M,start+j,a)];
            }
            h+=v*model.operators[a];
        }
        return h;
    };
    const double root=std::sqrt(3.),early=(3.-2.*root)/12.,late=(3.+2.*root)/12.,h=p.beta/double(ni-1);
    const auto imaginary_step=[&](size_t k) {
        Matrix a=imag_h(double(k)+.5-root/6.),b=imag_h(double(k)+.5+root/6.);
        return Matrix(exponential(-h*(early*a+late*b))*exponential(-h*(late*a+early*b)));
    };
    if(!path) {
        Matrix product=model.identity;
        for(size_t k=0;k+1<ni;++k) product=imaginary_step(k)*product;
        return blaze::trace(product);
    }
    path->steps.resize(ni-1);
    path->prefix.resize(ni);
    path->prefix[0]=model.identity;
    for(size_t k=0;k+1<ni;++k) {
        path->steps[k]=imaginary_step(k);
        path->prefix[k+1]=path->steps[k]*path->prefix[k];
    }
    path->partition=blaze::trace(path->prefix.back());
    return path->partition;
}

namespace {
using IntervalGaussianSampler=spinDMFT::Functions::IntervalGaussianSampler;

// The same staggered Strang step is used by direct and interval sampling.
class RealTimePrefix {
public:
    RealTimePrefix(const Model& model,const ParameterSpace& p,const Layout& layout,
        const Field& field,const std::vector<C>& mean,size_t start)
        : forward(model.identity),backward(model.identity),m_model(model),m_parameters(p),
          m_layout(layout),m_field(field),m_mean(mean),m_dt(p.delta_real_t/double(p.real_time_substeps)) {
        if(layout.intervals) m_boundary=kick(start*p.real_time_substeps);
    }

    void advance(size_t t) {
        const size_t nc=m_layout.components,q=m_parameters.real_time_substeps;
        for(size_t j=0;j<q;++j) {
            const size_t micro=(t-1)*q+j;
            Matrix eta=node(Sector::Eta,micro,m_model.hamiltonian);
            const double fraction=(double(j)+.5)/double(q);
            for(size_t a=0;a<nc;++a)
                eta+=((1.-fraction)*m_mean[(t-1)*nc+a]+fraction*m_mean[t*nc+a])*m_model.operators[a];
            Matrix right=kick(micro+1);
            const Matrix u=right*exponential(C(0,-m_dt)*eta)*m_boundary;
            const Matrix b=m_boundary*exponential(C(0,m_dt)*eta)*right;
            forward=u*forward; backward=backward*b;
            m_boundary=std::move(right);
        }
    }

    Matrix forward,backward;
private:
    Matrix node(Sector sector,size_t point,Matrix h) const {
        for(size_t a=0;a<m_layout.components;++a)
            h+=m_field[m_layout.flat(sector,point,a)]*m_model.operators[a];
        return h;
    }
    Matrix kick(size_t point) const {
        return exponential(C(0,-m_dt/4.)*node(Sector::Nu,point,
            Matrix(m_model.identity.rows(),m_model.identity.columns(),C{})));
    }

    const Model& m_model;
    const ParameterSpace& m_parameters;
    const Layout& m_layout;
    const Field& m_field;
    const std::vector<C>& m_mean;
    double m_dt;
    Matrix m_boundary;
};

template<class Correlations>
class ContourMeasurement {
public:
    ContourMeasurement(const Model& model,const ParameterSpace& p,const Layout& l,size_t nt)
        : sample{make_correlations<Correlations>(nt,model.sites,l.ni,p.correlation_symmetry_type,
                model.correlation_categories),
            make_magnetization<MagnetizationFor<Correlations>>(nt,model.sites,p.correlation_symmetry_type),
            std::vector<C>(nt),C{}},
          right_needed(l.components),m_model(model),m_left_needed(l.components),
          m_transformed(l.components),m_ni(l.ni) {
        for(auto ij:sample.correlations.categories) for(auto ab:sample.correlations.directions) {
            m_left_needed[3*ij[0]+ab[0]]=true;
            right_needed[3*ij[1]+ab[1]]=true;
        }
        for(size_t i=0;i<model.sites;++i) for(size_t a:sample.magnetization.directions)
            m_left_needed[3*i+a]=true;
    }

    void prepare_insertions(const MatsubaraPath& path,std::vector<Matrix>& insertions) const {
        insertions.resize(right_needed.size()*m_ni);
        Matrix suffix=m_model.identity;
        for(size_t k=m_ni;k-->0;) {
            for(size_t b=0;b<right_needed.size();++b) if(right_needed[b])
                insertions[b*m_ni+k]=suffix*m_model.operators[b]*path.prefix[k];
            if(k) suffix=suffix*path.steps[k-1];
        }
    }

    template<bool Group=false>
    void record(size_t t,const RealTimePrefix& prefix,const Matrix& density,
        const std::vector<Matrix>& insertions,RealType weight=1.) {
        const auto& forward=prefix.forward;
        const auto& backward=prefix.backward;
        const Matrix closed=forward*density*backward;
        sample.closure[t]+=weight*blaze::trace(closed);
        for(size_t a=0;a<m_left_needed.size();++a) if(m_left_needed[a])
            m_transformed[a]=backward*m_model.operators[a]*forward;
        for(size_t i=0;i<m_model.sites;++i) for(size_t a:sample.magnetization.directions) {
            const size_t index=3*i+a;
            C value=weight*contract(density,m_transformed[index]);
            if constexpr(Group)value+=magnetization(sample.magnetization,t,index);
            set_magnetization(sample.magnetization,t,index,value);
        }
        for(auto ij:sample.correlations.categories) for(auto ab:sample.correlations.directions) {
            const size_t a=3*ij[0]+ab[0],b=3*ij[1]+ab[1];
            for(size_t k=0;k<m_ni;++k) {
                C value=weight*contract(insertions[b*m_ni+k],m_transformed[a]);
                if constexpr(Group)value+=correlation(sample.correlations,t,a,b,k);
                set_correlation(sample.correlations,t,a,b,k,value);
            }
        }
    }

    BasicSample<Correlations> sample;
    std::vector<bool> right_needed;
private:
    const Model& m_model;
    std::vector<bool> m_left_needed;
    std::vector<Matrix> m_transformed;
    size_t m_ni;
};
}

template<class Correlations>
BasicSample<Correlations> measure_from_matsubara(const Model& model,const ParameterSpace& p,
    const Layout& l,const Field& field,const std::vector<C>& mean,const MatsubaraPath& path,
    std::vector<Matrix>& insertions,bool reuse_insertions) {
    const size_t nc=l.components,ni=l.ni,nt=l.intervals?p.num_RealTimeSteps+1:1;
    if((l.intervals && field.size()!=l.dimension()) || mean.size()!=nt*nc
        || path.prefix.size()!=ni || path.steps.size()+1!=ni
        || (reuse_insertions && insertions.size()!=nc*ni))
        throw std::invalid_argument("measurement grid mismatch");
    ContourMeasurement<Correlations> measurement(model,p,l,nt);
    if(!reuse_insertions)measurement.prepare_insertions(path,insertions);
    measurement.sample.partition=path.partition;
    RealTimePrefix prefix(model,p,l,field,mean,0);
    for(size_t t=0;t<nt;++t) {
        if(t)prefix.advance(t);
        measurement.record(t,prefix,path.prefix.back(),insertions);
    }
    return std::move(measurement.sample);
}

RealTimeSample measure_interval_group(const Model& model,const ParameterSpace& p,
    const std::vector<IntervalGaussianSampler::ContourFieldSample>& fields,
    const std::vector<size_t>& cuts,const std::vector<C>& mean) {
    const auto& l=p.real_time_layout;
    if(fields.empty()||cuts.empty()||cuts.back()!=p.num_RealTimeSteps)
        throw std::invalid_argument("interval group does not match the measurement grid");
    ContourMeasurement<ContourCorrelations> measurement(model,p,l,p.num_RealTimeSteps+1);
    const RealType inverse_count=RealType{1.}/static_cast<RealType>(fields.size());
    const Matrix zero(model.identity.rows(),model.identity.columns(),C{});
    Matrix incoming_density;
    std::vector<Matrix> incoming,thermal_insertions;
    MatsubaraPath path;
    size_t start{};
    for(const size_t end:cuts) {
        const bool carry=end<p.num_RealTimeSteps;
        Matrix outgoing_density=zero;
        std::vector<Matrix> outgoing;
        if(carry) {
            outgoing.resize(l.components*l.ni);
            for(size_t b=0;b<l.components;++b)if(measurement.right_needed[b])
                for(size_t tau=0;tau<l.ni;++tau)outgoing[b*l.ni+tau]=zero;
        }
        for(const auto& draw:fields) {
            const auto& field=draw.edge_field;
            if(start==0) {
                propagate_matsubara(model,p,l,field,mean,&path);
                measurement.prepare_insertions(path,thermal_insertions);
                measurement.sample.partition+=inverse_count*path.partition;
            }
            const auto& density=start?incoming_density:path.prefix.back();
            const auto& insertions=start?incoming:thermal_insertions;
            RealTimePrefix prefix(model,p,l,field,mean,start);
            if(start==0)measurement.record<true>(0,prefix,density,insertions,inverse_count);
            for(size_t t=start+1;t<=end;++t) {
                prefix.advance(t);
                measurement.record<true>(t,prefix,density,insertions,inverse_count);
            }
            if(carry) {
                outgoing_density+=inverse_count*(prefix.forward*density*prefix.backward);
                for(size_t b=0;b<l.components;++b)if(measurement.right_needed[b])
                    for(size_t tau=0;tau<l.ni;++tau) {
                        const size_t i=b*l.ni+tau;
                        outgoing[i]+=inverse_count*(prefix.forward*insertions[i]*prefix.backward);
                    }
            }
        }
        incoming_density=std::move(outgoing_density);
        incoming=std::move(outgoing);
        start=end;
    }
    return std::move(measurement.sample);
}

template<class Correlations>
BasicSample<Correlations> measure(const Model& model,const ParameterSpace& p,const Layout& l,
    const Field& field,const std::vector<C>& mean,bool partition_only) {
    if(partition_only) {
        const C partition=propagate_matsubara(model,p,l,field,mean,nullptr);
        return {make_correlations<Correlations>(1,0,0,'A'),
            make_magnetization<MagnetizationFor<Correlations>>(1,0,'A'),{},partition};
    }
    MatsubaraPath path;
    propagate_matsubara(model,p,l,field,mean,&path);
    std::vector<Matrix> insertions;
    return measure_from_matsubara<Correlations>(model,p,l,field,mean,path,insertions);
}
}

namespace CspinDMFT::Functions {
template PreparationSample measure_from_matsubara<MatsubaraCorrelations>(const Model&,const ParameterSpace&,
    const Layout&,const Field&,const std::vector<C>&,const MatsubaraPath&,std::vector<Matrix>&,bool);
template RealTimeSample measure_from_matsubara<ContourCorrelations>(const Model&,const ParameterSpace&,
    const Layout&,const Field&,const std::vector<C>&,const MatsubaraPath&,std::vector<Matrix>&,bool);
template PreparationSample measure<MatsubaraCorrelations>(const Model&,const ParameterSpace&,const Layout&,const Field&,const std::vector<C>&,bool);
template RealTimeSample measure<ContourCorrelations>(const Model&,const ParameterSpace&,const Layout&,const Field&,const std::vector<C>&,bool);
}
