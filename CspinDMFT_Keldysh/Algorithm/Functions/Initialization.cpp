#include "../main_header.h"
#include "../Storage_Concept/HDF5_Utilities.h"
namespace CspinDMFT::Functions {
namespace {
using namespace HDF5_Utilities;
struct InitialFile {
    Handle file,parameters;
    char symmetry=0;
    InitialFile(const Model& model,const ParameterSpace& p)
        :file(H5Fopen(p.initial_correlations_src_file.c_str(),H5F_ACC_RDONLY,H5P_DEFAULT),H5Fclose),
         parameters(H5Gopen2(file,"parameters",H5P_DEFAULT),H5Gclose) {
        if(read(parameters,"num_Spins",{},true)[0]!=double(model.sites)) throw std::invalid_argument("initial file cluster size differs");
        Handle attr(H5Aopen(parameters,"correlation_symmetry_type",H5P_DEFAULT),H5Aclose);
        Handle type(H5Aget_type(attr),H5Tclose);
        if(H5Tget_class(type)==H5T_STRING && H5Tis_variable_str(type)<=0) {
            std::vector<char> text(H5Tget_size(type)+1,0); check(H5Aread(attr,type,text.data())); symmetry=text[0];
        } else if(H5Tget_class(type)==H5T_INTEGER) check(H5Aread(attr,H5T_NATIVE_CHAR,&symmetry));
        else throw std::invalid_argument("unsupported initial symmetry metadata");
        direction_pairs(symmetry);
    }
};
}
MatsubaraCorrelations import_initial_correlations(const Model& model,const ParameterSpace& p) {
    const InitialFile source(model,p);
    const size_t ni=p.num_TimeSteps+1;
    if(read(source.parameters,"num_ImagTimePoints",{},true)[0]!=double(ni))
        throw std::invalid_argument("initial file imaginary-time step count differs from --numImagTimeSteps");
    MatsubaraCorrelations correlations(model.sites,ni,p.correlation_symmetry_type,model.correlation_categories);
    MatsubaraCorrelations loaded(model.sites,ni,source.symmetry,model.correlation_categories);
    Handle source_re(H5Gopen2(source.file,"preparation/Re_correlation",H5P_DEFAULT),H5Gclose);
    Handle source_im(H5Gopen2(source.file,"preparation/Im_correlation",H5P_DEFAULT),H5Gclose);
    const auto missing=[&](const std::string& pair) {
        return H5Lexists(source_re,pair.c_str(),H5P_DEFAULT)==0 &&
               H5Lexists(source_im,pair.c_str(),H5P_DEFAULT)==0;
    };
    std::optional<ContourCorrelations> isolated;
    for(auto ij:loaded.categories) {
        const auto i=ij[0],j=ij[1];
        std::string pair=std::to_string(i+1)+"-"+std::to_string(j+1);
        bool reverse=false;
        if(((i==j && model.local_b_representative==i) || (i!=j && model.ordered_correlation_weights)) && missing(pair)) {
            if(i!=j) {
                pair=std::to_string(j+1)+"-"+std::to_string(i+1);
                reverse=!missing(pair);
            }
            if(!reverse) {
                if(!isolated) isolated=isolated_correlations(model,p,1);
                for(auto ab:correlations.directions) for(size_t k=0;k<ni;++k) {
                    const auto a=3*i+ab[0],b=3*j+ab[1];
                    correlations.set(a,b,k,isolated->x(0,a,b,k));
                }
                continue;
            }
        }
        auto re=read(source_re,pair.c_str(),{loaded.directions.size(),ni});
        auto im=read(source_im,pair.c_str(),{loaded.directions.size(),ni});
        for(size_t d=0;d<loaded.directions.size();++d) for(size_t k=0;k<ni;++k) {
            const auto ab=loaded.directions[d];
            const C value(re[d*ni+k],im[d*ni+k]);
            // Reflect tau and conjugate when an equilibrium checkpoint only stored the reverse.
            if(reverse) loaded.set(3*i+ab[1],3*j+ab[0],ni-1-k,std::conj(value));
            else loaded.set(3*i+ab[0],3*j+ab[1],k,value);
        }
        // Both uniform grids share the same tau/beta at each index.
        for(auto ab:correlations.directions) {
            const auto a=3*i+ab[0],b=3*j+ab[1];
            for(size_t k=0;k<ni;++k) correlations.set(a,b,k,loaded.x(a,b,k));
        }
    }
    return correlations;
}
ClusterMagnetization import_initial_magnetization(const Model& model,const ParameterSpace& p) {
    const InitialFile source(model,p);
    ClusterMagnetization loaded(model.sites,source.symmetry),moments(model.sites,p.correlation_symmetry_type);
    const auto re=read(source.file,"preparation/Re_magnetization",{1,model.sites,3});
    const auto im=read(source.file,"preparation/Im_magnetization",{1,model.sites,3});
    for(size_t i=0;i<model.sites;++i) for(size_t a:loaded.directions)
        loaded.set(3*i+a,C(re[3*i+a],im[3*i+a]));
    for(size_t i=0;i<model.sites;++i) for(size_t a:moments.directions) moments.set(3*i+a,loaded.m(3*i+a));
    return moments;
}
}
