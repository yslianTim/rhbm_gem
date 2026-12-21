#include "core/classifier/ElementClassifier.hpp"
#include "core/estimator/joint_component/WidthCalibration.hpp"
#include "core/features/JointSignalFeatures.hpp"
#include "core/features/LocalGeometry.hpp"

#include <rhbm_gem/data/io/DataRepository.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace rhbm_gem;
using namespace rhbm_gem::core;
using namespace rhbm_gem::core::classifier;

namespace {

void WritePrediction(std::ostream & out, const ElementPrediction & p)
{
    constexpr std::array statuses{"predicted", "unknown", "ambiguous", "unavailable"};
    out << ',' << (p.candidate ? kClassificationClasses[*p.candidate] : "")
        << ',' << (p.element ? kClassificationClasses[*p.element] : "")
        << ',' << statuses.at(static_cast<std::size_t>(p.status));
}

} // namespace

int main(int argc, char ** argv) try
{
    if (argc != 7) throw std::invalid_argument("Expected model.json key baseline.db current.db pass|fail output.csv");
    const ElementClassifier classifier{FittedClassificationModel::Load(argv[1])};
    const auto & fit = classifier.Model();
    if (fit.ArtifactSha256() != kClassificationArtifactSha256) throw std::runtime_error("Expected frozen v14");
    std::vector<std::size_t> labels;
    for (const auto & id : fit.Identities()) labels.push_back(id.label);
    std::vector<std::size_t> order(labels.size());
    std::iota(order.begin(), order.end(), 0);
    const auto knn = KnnClassifier::Fit(fit.Integrated().references, labels, order, fit.Integrated().dimensions, kClassificationClasses.size());

    const auto load = [&](const char * path) {
        return DataRepository(path, DataRepository::Access::ReadOnly).LoadModel(argv[2]);
    };
    const bool baseline = std::string_view(argv[3]) == argv[4];
    const bool passed = std::string_view(argv[5]) == "pass";
    const auto model = load(argv[4]);
    const auto & joint = model->GetAnalysisView().GetJointResult().value();
    const auto calibration = joint_component::CalibrateGlobalWidth(joint.initialization);
    const auto signal = passed ? features::ExtractAcceptedJointSignal(joint) : features::AcceptedJointSignal{};
    auto current = passed ? PrepareClassificationFeatures(*model).targets : std::vector<ClassificationFeatures>{};
    const auto original = baseline ? nullptr : load(argv[3]);
    auto p10 = baseline ? std::vector<ClassificationFeatures>{} : PrepareClassificationFeatures(*original).targets;

    std::vector<const AtomObject *> atoms;
    for (const auto & atom : model->GetAtomList())
        if (atom->GetElement() != Element::HYDROGEN &&
            std::ranges::all_of(atom->GetPositionRef(), [](double x) { return std::isfinite(x); }))
            atoms.push_back(atom.get());
    const auto tree = KDTreeAlgorithm<const AtomObject>::BuildKDTree(atoms);
    std::vector<int> ids;
    for (const auto * atom : model->GetSelectedAtoms())
        if (atom->GetElement() != Element::HYDROGEN) ids.push_back(atom->GetSerialID());
    std::ranges::sort(ids);
    if ((!baseline && ids.size() != p10.size()) || (passed && ids.size() != current.size()))
        throw std::runtime_error("Output population changed");

    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(argv[6]);
    out << std::setprecision(17);
    out << "atom_serial_id,Z,main,count,nearest,members,top15,support,x0,x1,x2,x3,x4,x5,x6,x7,x8,sum2,distance,mean4,mean3,mean2,magnitude,relative_width,fraction,shell_contrast,angular_dispersion,"
           "amplitude,width,charge,donor_rate,p10_vote,p10_element,p10_status,p01_vote,p01_element,p01_status\n";
    std::vector<std::string> rows;
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        const auto & atom = *model->FindAtomPtr(ids[i]);
        if ((passed && current[i].serial != ids[i]) || (!baseline && (p10[i].serial != ids[i] ||
            original->FindAtomPtr(ids[i])->GetElement() != atom.GetElement())))
            throw std::runtime_error("Target identity changed");
        std::vector<int> members;
        const auto g = features::FindLocalGeometry<const AtomObject>(tree.get(), &atom, atoms.size(), &members);
        if (!g.mean_distances) throw std::runtime_error("Four finite neighbors required for diagnostics");
        const auto & [four, three, two] = *g.mean_distances;
        const auto geometry = features::BuildClassificationGeometry(tree.get(), atom, g).value();
        if (passed && current[i].geometry != geometry) throw std::runtime_error("Geometry mismatch");
        const auto label = ClassificationLabel(atom.GetElement());
        std::ostringstream row;
        row << std::setprecision(17) << ids[i] << ',' << static_cast<int>(atom.GetElement()) << ','
            << atom.IsMainChainAtom() << ',' << g.count << ',' << g.nearest << ',';
        for (int id : members) row << id << ' ';
        row << ',';
        if (passed && current[i].signal)
        {
            const auto x = fit.Integrated().Transform(geometry, *current[i].signal);
            const auto neighbors = knn.Nearest(x, kClassificationNeighbors);
            if (!neighbors.failure.empty()) throw std::runtime_error(neighbors.failure);
            int support = 0;
            for (const auto & neighbor : neighbors.rows)
            {
                row << neighbor.sample_index << ' ';
                support += neighbor.label == label;
            }
            row << ',';
            if (label) row << static_cast<double>(support) / kClassificationNeighbors;
            for (double value : x) row << ',' << value;
        }
        else row << std::string(1 + FeatureVector{}.size(), ',');
        row << ',' << g.sum / features::kLocalGeometryRadius << ',' << g.distance << ',' << four << ',' << three << ',' << two;
        if (passed && current[i].signal)
            for (double value : *current[i].signal) row << ',' << value;
        else row << ",,,,";
        row << ',' << geometry.back();
        if (passed)
        {
            const auto & point = signal.points.at(ids[i]);
            row << ',' << point.amplitude << ',' << point.width << ',' << point.charge;
        }
        else row << ",,,";
        row << ',' << calibration.qualified_donor_coverage;
        rows.push_back(row.str());
        if (!baseline)
        {
            if (passed) current[i].geometry = p10[i].geometry;
            p10[i].geometry = geometry;
        }
    }
    const auto geometry_only = classifier.Predict(baseline ? current : p10, 4);
    const auto signal_only = !baseline && passed ? classifier.Predict(current, 4) : std::vector<ElementPrediction>{};
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        out << rows[i];
        WritePrediction(out, geometry_only[i]);
        WritePrediction(out, baseline ? geometry_only[i] : !passed ? ElementPrediction{} : signal_only[i]);
        out << '\n';
    }
    return 0;
}
catch (const std::exception & e)
{
    std::cerr << e.what() << '\n';
    return 1;
}
