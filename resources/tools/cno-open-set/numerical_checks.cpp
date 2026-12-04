#include "RejectionScores.hpp"
#include "core/classifier/ClassificationFeatures.hpp"
#include "core/classifier/KnnClassifier.hpp"
#include "core/features/FeatureScaler.hpp"
#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <bit>
#include <iostream>

using namespace rhbm_gem;
using namespace rhbm_gem::core;
using namespace rhbm_gem::core::classifier;

namespace {

void Check(bool ok, const char * name)
{
    if (!ok) throw std::runtime_error(name);
}

template<class Compute>
void CheckThrows(Compute compute, const char * name)
{
    try { compute(); }
    catch (const std::runtime_error &) { return; }
    throw std::runtime_error(name);
}

void GeometryChecks()
{
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (const auto position : {0., 0., 1., 2., 9., std::numeric_limits<double>::quiet_NaN()})
    {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(static_cast<int>(atoms.size() + 1));
        atom->SetElement(Element::CARBON);
        atom->SetPosition(position, 0., 0.);
        atoms.push_back(std::move(atom));
    }
    std::vector<const AtomObject *> finite{atoms[0].get(), atoms[1].get(), atoms[2].get(), atoms[3].get(), atoms[4].get()};
    const auto tree = KDTreeAlgorithm<const AtomObject>::BuildKDTree(finite);
    std::vector<int> ids;
    const auto center = features::FindLocalGeometry<const AtomObject>(tree.get(), atoms[0].get(), finite.size(), &ids);
    Check(ids == std::vector{2, 3, 4} && center.sum == 3. && center.sum / 2 == 1.5 && center.distance == 0.,
        "Inclusive boundary, duplicate coordinates, identity exclusion or sum");
    const auto isolated = features::FindLocalGeometry<const AtomObject>(tree.get(), atoms[4].get(), finite.size());
    Check(isolated.sum / 2 == 0. && isolated.distance == 7., "Zero neighbor sum");

    ModelObject model(std::move(atoms));
    model.SelectAtoms([](const auto &) { return true; });
    const auto prepared = PrepareClassificationFeatures(model);
    Check(prepared.targets.size() == 6 && !prepared.targets.back().geometry
        && prepared.targets[0].geometry->at(0) == 3., "Finiteness and unmodified geometry");
}

template<std::size_t N>
void ScalingChecks(const std::array<double, N> & raw, bool active, bool fallback)
{
    auto original = raw, scaled = raw;
    for (auto & value : scaled) value /= 2;
    const auto a = features::FitFrozenMadColumn(original), b = features::FitFrozenMadColumn(scaled);
    Check(a.active == active && b.active == active && a.zero_mad_fallback == fallback
        && b.zero_mad_fallback == fallback, "MAD activity and fallback");
    for (const auto value : raw)
    {
        const auto base = features::TransformFrozenMadValue(value, a);
        const auto dimensionless = features::TransformFrozenMadValue(value / 2, b);
        Check(std::bit_cast<std::uint64_t>(base) == std::bit_cast<std::uint64_t>(dimensionless), "MAD binary64 invariance");
    }
}

void DistanceChecks()
{
    std::vector<FeatureVector> references;
    std::vector<std::size_t> classes;
    std::array<std::vector<KnnNeighbor>, 3> groups;
    for (std::size_t label = 0; label < 3; ++label)
        for (std::size_t i = 0; i < 16; ++i)
        {
            groups[label].push_back({0., references.size(), label});
            classes.push_back(label);
            references.push_back({static_cast<double>(i / 2), static_cast<double>(label), 1., 2., 3.});
        }
    constexpr FeatureVector query{};
    constexpr std::array scales{1., 1., 1., 1., 1.};
    const auto actual = cno_research::Score(query, references, classes, true);
    for (std::size_t label = 0; label < 3; ++label)
        for (std::size_t k = 0; k < cno_research::kRejectionNeighbors.size(); ++k)
        {
            const auto m = cno_research::kRejectionNeighbors[k];
            const auto expected = RerankKnnCandidates(groups[label], m, query, references, scales);
            Check(expected.failure.empty() && expected.rows.size() == m, "Equal-weight distance cross-check");
            double sum{};
            for (const auto & row : expected.rows) sum += row.squared_distance;
            Check(actual.integrated[label][k] == sum / static_cast<double>(m)
                && actual.signal[label][k] == 14., "Mean of m closest by class");
        }
    CheckThrows([&] { cno_research::Score(query, std::span(references).first(14), std::span(classes).first(14), true); },
        "Insufficient class support");
    CheckThrows([&] { cno_research::SquaredGap(std::numeric_limits<double>::max(), 0.); }, "Distance overflow");
    CheckThrows([&] { cno_research::SquaredGap(std::numeric_limits<double>::min(), 0.); }, "Distance underflow");
}

} // namespace

int main()
try
{
    GeometryChecks();
    ScalingChecks(std::array{0., 0., 0.}, false, false);
    ScalingChecks(std::array{0., 0., 0., 4., 8.}, true, true);
    ScalingChecks(std::array{0x1p900, 0x1.8p900, 0x1p901}, true, false);
    DistanceChecks();
    std::cout << "Geometry, scaling and class-distance checks passed\n";
}
catch (const std::exception & error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
