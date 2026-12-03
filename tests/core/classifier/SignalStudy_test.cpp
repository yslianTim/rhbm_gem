#include "../../../resources/tools/developer/SignalStudy.hpp"
#include "../../../resources/tools/developer/MatchedFitSignalStudy.hpp"
#include "../../../resources/tools/developer/CoordinateReplay.hpp"
#include "core/classifier/GroupedValidation.hpp"
#include "support/CommandTestHelpers.hpp"

#include <gtest/gtest.h>
#include <numbers>

namespace rhbm_gem::core::classifier {
namespace {
using namespace study;

TEST(SignalStudyTest, MatchedCenterAndFiniteSupportHaveAnalyticValues)
{
    const SignalSite site{{0.,0.,0.},0,{3., .5, -.2}};
    const auto center = 3. * std::pow(2. * std::numbers::pi * .25, -1.5)
        - .2 * std::sqrt(2. / std::numbers::pi) / .5;
    EXPECT_DOUBLE_EQ(SignalValue(Response::Matched, site, 0.), center);
    EXPECT_DOUBLE_EQ(SignalValue(Response::Matched, site, .49),
        3. * std::pow(2. * std::numbers::pi * .25, -1.5) * std::exp(-.49 / .5)
        - .2 * std::erf(.7 / (.5 * std::sqrt(2.))) / .7);
    EXPECT_EQ(SignalValue(Response::Matched, site, 6.251), 0.);
    EXPECT_NE(SignalValue(Response::Matched, site, 6.25), 0.);
    EXPECT_FALSE(RelativeError(1., 0.));
    EXPECT_DOUBLE_EQ(*RelativeError(-1., -2.), .5);
}

TEST(SignalStudyTest, NeutralCarbonMatchesTabulatedReciprocalSpaceIntegral)
{
    // IUCr Table 4.3.2.3 uses s = q/2. Integrate the radial inverse in cycles/angstrom.
    constexpr std::array a{.0489,.2091,.7537,1.1420,.3555};
    constexpr std::array b{.1140,1.0825,5.4281,17.8811,51.1341};
    constexpr double pi = std::numbers::pi, step = .002, normalization = 47.87764193;
    constexpr int samples = 6000;
    for (const auto sigma : {.45,.60,.75})
    {
        const auto potential = NeutralPotential(sigma);
        for (const auto r : {0.,.6,1.8,2.5})
        {
            double integral{};
            for (int i = 0; i <= samples; ++i)
            {
                const auto q = step * i;
                double scattering{};
                for (std::size_t j = 0; j < a.size(); ++j)
                    scattering += a[j]*std::exp(-b[j]*q*q/4.);
                const auto argument = 2*pi*q*r;
                const auto sinc = argument == 0. ? 1. : std::sin(argument)/argument;
                const auto weight = i == 0 || i == samples ? 1 : i%2 == 0 ? 2 : 4;
                integral += weight*q*q*sinc*scattering*std::exp(-2*pi*pi*sigma*sigma*q*q);
            }
            EXPECT_NEAR(potential.GetPotentialValue(Element::CARBON,r,0.),
                4*pi*normalization*step/3.*integral,2e-10);
        }
    }
}

TEST(SignalStudyTest, MatchedFitShapeUsesCanonicalJacobianAndDetectsRank)
{
    constexpr double step = 1e-6;
    for (const auto r : {0.,1e-6,.5,1.,2.5})
    {
        const auto j = MatchedFitJacobian(r*r);
        auto before = kMatchedFitBaseline, after = kMatchedFitBaseline;
        before.parameters[1] *= std::exp(-step);
        after.parameters[1] *= std::exp(step);
        EXPECT_NEAR(j(1), (SignalValue(Response::Matched,after,r*r) -
            SignalValue(Response::Matched,before,r*r))/(2*step), 2e-9);
    }
    const std::array repeated_centers{0.,0.,0.,0.};
    EXPECT_THROW(MakeMatchedFitShapes(repeated_centers),std::invalid_argument);
    const auto support = MatchedFitStencil(.5,{.11,.23,.40});
    const auto shapes = MakeMatchedFitShapes(support);
    EXPECT_EQ(shapes.rank,3);
    for (double residual : shapes.tangent_fraction) EXPECT_LT(residual,1e-10);
    auto left = kMatchedFitBaseline, right = kMatchedFitBaseline;
    left.label = 0;
    right.label = 2;
    double distance{};
    for (const auto square : support)
    {
        EXPECT_DOUBLE_EQ(MatchedFitResponse(left,square,0.,shapes),
            MatchedFitResponse(right,square,0.,shapes));
        const auto delta = MatchedFitResponse(left,square,.075,shapes)-MatchedFitResponse(right,square,.075,shapes);
        distance += delta*delta;
    }
    EXPECT_GT(distance,0.);
    EXPECT_DOUBLE_EQ(MatchedFitResponse(left,std::numeric_limits<double>::max(),.075,shapes),0.);
}

TEST(SignalStudyTest, MatchedFitParentsRetainCounterfactualSupport)
{
    const auto & condition = kMatchedFitConditions[1];
    const auto first = MatchedFitSites(condition,0,0);
    for (unsigned parent = 0; parent < kSignalParents; ++parent)
    {
        const auto initial = MatchedFitSites(condition,parent,0);
        if (parent != 0) EXPECT_NE(initial[0].position,first[0].position);
        for (std::size_t i = 0; i < initial.size(); ++i)
        {
            std::array<unsigned,4> labels{};
            for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
            {
                const auto site = MatchedFitSites(condition,parent,rotation)[i];
                EXPECT_EQ(site.position,initial[i].position);
                EXPECT_EQ(site.parameters,kMatchedFitBaseline.parameters);
                ++labels[site.label];
            }
            EXPECT_EQ(labels,(std::array<unsigned,4>{1,1,1,1}));
        }
    }
}

TEST(SignalStudyTest, CounterfactualAssignmentsAreBalancedAndReproducible)
{
    const auto & negative = kSignalConditions.front();
    const auto positive = SignalCondition{"positive"};
    for (unsigned parent = 0; parent < kSignalParents; ++parent)
    {
        const auto initial = SignalSites(positive, parent, 0);
        std::array<std::array<unsigned,4>, kSignalSites> by_site{};
        for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
        {
            const auto rows = SignalSites(positive, parent, rotation);
            const auto repeated = SignalSites(positive, parent, rotation);
            const auto negatives = SignalSites(negative, parent, rotation);
            const auto first_negative = SignalSites(negative, parent, 0);
            std::array<unsigned,4> balance{};
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                EXPECT_EQ(rows[i].position, initial[i].position);
                EXPECT_EQ(rows[i].position, repeated[i].position);
                EXPECT_EQ(rows[i].parameters, repeated[i].parameters);
                EXPECT_EQ(rows[i].label, repeated[i].label);
                EXPECT_EQ(negatives[i].parameters, first_negative[i].parameters);
                EXPECT_EQ(negatives[i].position, first_negative[i].position);
                EXPECT_EQ(std::lround((rows[i].parameters[0] - 7.2) / 2.5 + 1.5), rows[i].label);
                ++balance[rows[i].label];
                ++by_site[i][rows[i].label];
            }
            EXPECT_EQ(balance, (std::array<unsigned,4>{6,6,6,6}));
        }
        for (const auto & counts : by_site) EXPECT_EQ(counts, (std::array<unsigned,4>{1,1,1,1}));
    }
}

TEST(SignalStudyTest, NoiseGridAndMapScaleFollowTheRecordedContract)
{
    const auto clean = SignalCondition{"clean"};
    const auto sites = SignalSites(clean, 1, 2);
    const auto original = SignalMap(clean, sites, 1, 2);
    const auto doubled = SignalMap(SignalCondition{"double",1.8,.5,0.,2.}, sites, 1, 2);
    const auto noisy = SignalMap(SignalCondition{"noisy",1.8,.5,.05}, sites, 1, 2);
    const auto repeated = SignalMap(SignalCondition{"noisy",1.8,.5,.05}, sites, 1, 2);
    EXPECT_EQ(original.GetGridSpacing(), (std::array{.5,.5,.5}));
    double signal{}, error{};
    for (std::size_t i = 0; i < original.GetMapValueArraySize(); ++i)
    {
        const auto y = original.GetMapValue(i);
        EXPECT_EQ(doubled.GetMapValue(i), 2. * y);
        EXPECT_EQ(noisy.GetMapValue(i), repeated.GetMapValue(i));
        signal += y*y;
        const auto difference = noisy.GetMapValue(i) - y;
        error += difference*difference;
    }
    EXPECT_NEAR(std::sqrt(error/signal), .05, .001);
    const auto varying = SignalSites(SignalCondition{"width",1.8,.5,0.,1.,1,true}, 1, 2);
    for (const auto & site : varying)
    {
        EXPECT_GE(site.parameters[1], .55);
        EXPECT_LE(site.parameters[1], .85);
    }
}

TEST(SignalStudyTest, AllRotationsOfEachParentStayInOneGroup)
{
    ClassificationDataset data;
    for (unsigned parent = 0; parent < kSignalParents; ++parent)
        for (unsigned rotation = 0; rotation < kSignalRotations; ++rotation)
        {
            ClassificationSource source;
            source.validation_group = source.map_family = std::to_string(parent);
            source.model_key = std::to_string(parent) + "/" + std::to_string(rotation);
            ClassificationSample sample;
            sample.source_index = data.sources.size();
            data.sources.push_back(std::move(source));
            data.samples.push_back(std::move(sample));
        }
    const auto groups = BuildIndependentGroups(data);
    ASSERT_EQ(groups.size(), kSignalParents);
    for (const auto & group : groups)
    {
        EXPECT_EQ(group.samples.size(), kSignalRotations);
        for (const auto sample : group.samples)
            EXPECT_EQ(data.sources[data.samples[sample].source_index].validation_group, group.id);
    }
}

TEST(SignalStudyTest, PerturbationIsReproducibleAndKeepsNoncoordinateFields)
{
    const command_test::ScopedTempDir temporary("rhbm_geometry_replay");
    const auto & directory = temporary.path();
    const auto input = directory / "clean.cif";
    {
        std::ofstream out(input);
        out << "data_replay\n_refine.ls_d_res_high 1.50\nloop_\n_atom_site.id\n_atom_site.type_symbol\n"
            "_atom_site.label_atom_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
            "1 C 'CA carbon' 3.0 4.0 5.0\n2 H H1 6.0 7.0 8.0\n3 N N1 9.0 10.0 11.0\n#\n";
    }
    const auto a = directory / "a.cif", b = directory / "b.cif", c = directory / "c.cif";
    EXPECT_EQ(WritePerturbedCif(input,a,.05,20261201,1), 2u);
    EXPECT_EQ(WritePerturbedCif(input,b,.05,20261201,1), 2u);
    EXPECT_EQ(WritePerturbedCif(input,c,.05,20261202,1), 2u);
    const auto read = [](const auto & path) {
        std::ifstream stream(path);
        std::ostringstream text;
        text << stream.rdbuf();
        return text.str();
    };
    EXPECT_EQ(read(a),read(b));
    EXPECT_NE(read(a),read(c));
    EXPECT_NE(read(a),read(input));
    EXPECT_NE(read(a).find("2 H H1 6.0 7.0 8.0"),std::string::npos);
    EXPECT_NE(read(a).find("1 C 'CA carbon' "),std::string::npos);
    EXPECT_NE(read(a).find("_refine.ls_d_res_high 1.50"),std::string::npos);
}
} // namespace
} // namespace rhbm_gem::core::classifier
