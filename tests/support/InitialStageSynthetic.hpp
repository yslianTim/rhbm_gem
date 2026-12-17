#pragma once
#include "core/estimator/joint_component/Numerics.hpp"
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/MapObject.hpp>
#include <cmath>
#include <memory>
#include <vector>

namespace joint_component_test {
// Known normalized Gaussian truth for isolated/crowded production regressions.
inline std::unique_ptr<rhbm_gem::ModelObject> InitialStageSyntheticModel(double separation)
{
    using namespace rhbm_gem;
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (int i=0;i<24;++i)
    {
        auto atom=std::make_unique<AtomObject>();
        atom->SetSerialID(i+1); atom->SetElement(Element::CARBON);
        atom->SetPosition(.13+separation*(i%4),.17+separation*((i/4)%3),
            .19+separation*(i/12));
        atoms.push_back(std::move(atom));
    }
    auto model=std::make_unique<ModelObject>(std::move(atoms));
    model->SelectAllAtoms(); return model;
}
inline std::unique_ptr<rhbm_gem::MapObject> InitialStageSyntheticMap(const rhbm_gem::ModelObject & model,double spacing)
{
    using namespace rhbm_gem;
    namespace n = rhbm_gem::core::joint_component;
    const auto last=model.GetAtomList().back()->GetPosition();
    const std::array<double,3> origin{-3.,-3.,-3.};
    std::array<int,3> dims{};
    for (std::size_t k=0;k<3;++k) dims[k]=static_cast<int>(std::ceil((last[k]+6.)/spacing));
    const auto count=static_cast<std::size_t>(dims[0])*static_cast<std::size_t>(dims[1])*static_cast<std::size_t>(dims[2]);
    auto values=std::make_unique<double[]>(count);
    for (int z=0;z<dims[2];++z) for (int y=0;y<dims[1];++y) for (int x=0;x<dims[0];++x)
    {
        const std::array<double,3> p{std::fma(x,spacing,origin[0]),std::fma(y,spacing,origin[1]),
            std::fma(z,spacing,origin[2])};
        double value=1e-4*std::sin(std::fma(.73,z,std::fma(2.13,x,1.57*y)));
        for (std::size_t i=0;i<model.GetAtomList().size();++i)
        {
            const auto q=model.GetAtomList()[i]->GetPosition(); double square=0;
            for (std::size_t k=0;k<3;++k) square=std::fma(p[k]-q[k],p[k]-q[k],square);
            const double amplitude=std::fma(.02,static_cast<double>(i),1.5);
            const double tau=std::fma(.005,static_cast<double>(i),.35);
            value=std::fma(amplitude,n::EvaluateKernel(square,tau,2.5).gaussian,value);
        }
        const auto index=static_cast<std::size_t>(x)+static_cast<std::size_t>(dims[0])*(static_cast<std::size_t>(y)+static_cast<std::size_t>(dims[1])*static_cast<std::size_t>(z));
        values[index]=value;
    }
    return std::make_unique<MapObject>(dims,std::array<double,3>{spacing,spacing,spacing},origin,std::move(values));
}
} // namespace joint_component_test
