#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/math/GaussianModel3D.hpp>

#ifdef HAVE_ROOT
class TH1D;
class TH2D;
class TGraphErrors;
class TF1;
#endif

namespace rhbm_gem {

class AtomObject;
class ModelObject;
class ModelAnalysisView;
class AtomLocalPotentialView;

enum class DistanceResponseSource
{
    AllSampling,
    PeeledObservation
};

enum class QScoreMode { Standard, JointPeeledStandard, JointPeeledModel };
inline constexpr std::array<const char *,3> QScoreMethodLabels{
    "Standard QScore", "Joint-Peeled QScore (standard reference)",
    "Joint-Peeled QScore (Joint model reference)"};
using ResidueQScoreMap = std::map<std::string,std::map<int,double>>;
ResidueQScoreMap CollectResidueQScores(const ModelObject &, QScoreMode);
std::pair<double,double> QScoreDisplayRange(const std::vector<double> &);

class PotentialPlotBuilder
{
    ModelObject * m_model_object{ nullptr };
    AtomObject * m_atom_object{ nullptr };

public:
    explicit PotentialPlotBuilder(ModelObject * model_object);
    explicit PotentialPlotBuilder(AtomObject * atom_object);

#ifdef HAVE_ROOT
    std::unique_ptr<::TH1D> CreateAtomGausEstimateHistogram(GroupKey group_key, int par_id) const;
    std::unordered_map<std::string, std::unique_ptr<::TGraphErrors>> CreateAtomGausEstimateToSequenceIDGraphMap(std::size_t main_chain_element_id, const int par_id, Residue residue=Residue::UNK);
    std::unordered_map<std::string, std::unique_ptr<::TGraphErrors>> CreateAverageQScoreToSequenceIDGraphMap(QScoreMode mode);
    std::unique_ptr<::TGraphErrors> CreateAtomGausEstimateToResidueGraph(const std::vector<GroupKey> & group_key_list, const int par_id);
    std::unique_ptr<::TGraphErrors> CreateAtomGausEstimateToAtomIdGraph(const std::map<std::string, GroupKey> & group_key_map, const std::vector<std::string> & atom_id_list, const int par_id);
    std::unique_ptr<::TGraphErrors> CreateAtomGausEstimateScatterGraph(GroupKey group_key, int par1_id, int par2_id, bool select_outliers=false);
    std::unique_ptr<::TGraphErrors> CreateAtomGausEstimateScatterGraph(const std::vector<GroupKey> & group_key_list, int par1_id, int par2_id);
    std::unique_ptr<::TGraphErrors> CreateJointStageParameterScatterGraph(Element element, int choice);
    std::unique_ptr<::TGraphErrors> CreateDistanceToResponseGraph(
        DistanceResponseSource source);
    std::unique_ptr<::TGraphErrors> CreateBinnedDistanceToSamplingValueGraph(int bin_size=20, double x_min=0.0, double x_max=2.0);
    std::unique_ptr<::TH2D> CreateDistanceToPeeledResponseHistogram(GroupKey group_key, int bin_size_x=10, double x_min=0.0, double x_max=2.0, int bin_size_y=500, double y_min=-100.0, double y_max=100.0);
    std::unique_ptr<::TH2D> CreateDistanceToPeeledResponseHistogram(const std::vector<AtomObject *> & atom_list, int bin_size_x, double x_min, double x_max, int bin_size_y, double y_min, double y_max);
    std::unique_ptr<::TH2D> CreateDistanceToOriginalMapValueHistogram(const std::vector<AtomObject *> & atom_list, int bin_size_x, double x_min, double x_max, int bin_size_y, double y_min, double y_max);
    std::unique_ptr<::TH2D> CreateDistanceToNeighborContributionHistogram(const std::vector<AtomObject *> & atom_list, int bin_size_x, double x_min, double x_max, int bin_size_y, double y_min, double y_max);
    std::unique_ptr<::TGraphErrors> CreateInRangeAtomsToGausEstimateGraph(GroupKey group_key, double range, int par_id);
    std::unique_ptr<::TGraphErrors> CreateCOMDistanceToGausEstimateGraph(GroupKey group_key, int par_id);
    std::unique_ptr<::TGraphErrors> CreateAtomXYPositionTomographyGraph(
        double normalized_z_pos, double z_ratio_window, bool selected_joint_outputs=false);
    static std::unique_ptr<::TGraphErrors> CreateBinnedSamplingValueScatterGraph(
        AtomKey atom_key,
        ModelObject * model1,
        ModelObject * model2,
        int bin_size,
        double x_min,
        double x_max);
    static std::vector<AtomObject *> CollectComponentAtomMembers(
        const ModelAnalysisView & model_view,
        AtomKey atom_key);
    static std::optional<GaussianModel3DWithUncertainty> ComputeComponentAtomAveragePrior(
        const ModelAnalysisView & model_view,
        AtomKey atom_key);
    std::unique_ptr<::TF1> CreateAtomLocalGausFunctionFinal() const;
    std::unique_ptr<::TF1> CreateAtomGroupGausFunctionMean(GroupKey group_key) const;
    std::unique_ptr<::TF1> CreateAtomGroupGausFunctionPrior(GroupKey group_key) const;
    std::unique_ptr<::TF1> CreateComponentAtomAverageGausFunctionPrior(AtomKey atom_key) const;

private:
    ModelAnalysisView GetModelView() const;
    AtomLocalPotentialView GetLocalEntry() const;
    bool IsModelObjectAvailable() const;
    bool IsAtomLocalEntryAvailable() const;
    bool IsAvailableAtomGroupKey(GroupKey group_key) const;
#endif
};

} // namespace rhbm_gem
