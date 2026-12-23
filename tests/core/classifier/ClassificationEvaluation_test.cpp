#include "core/classifier/ClassificationEvaluation.hpp"
#include "core/classifier/ElementClassifier.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>

#include <gtest/gtest.h>

namespace rhbm_gem::core::classifier {
namespace {

TEST(ClassificationEvaluation, SeparatesOtherGroundTruthAndThreeAbstentionStatuses)
{
    using enum PredictionStatus;
    const ClassificationOutcome outcomes[]{
        {Element::CARBON, 0, Predicted, 0}, {Element::CARBON, {}, Unknown, 0},
        {Element::NITROGEN, {}, Ambiguous, 1}, {Element::OXYGEN, {}, Unavailable},
        {Element::SULFUR, {}, Unknown}, {Element::PHOSPHORUS, 0, Predicted},
        {Element::UNK, 0, Predicted}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.confusion[0], (std::array<std::size_t, 6>{1, 0, 0, 1, 0, 0}));
    EXPECT_EQ(result.confusion[3], (std::array<std::size_t, 6>{1, 0, 0, 1, 0, 0}));
    EXPECT_EQ(result.labeled_count, 6u);
    EXPECT_EQ(result.ambiguous_count, 1u);
    EXPECT_EQ(result.unavailable_count, 1u);
    EXPECT_EQ(result.excluded_label_count, 1u);
    EXPECT_EQ(result.closed_accuracy, .75);
    EXPECT_EQ(result.known_coverage, .25);
    EXPECT_EQ(result.known_effective_accuracy, .25);
    EXPECT_EQ(result.known_false_rejection, .25);
    EXPECT_EQ(result.known_abstention, .75);
    EXPECT_EQ(result.unknown_recall, .5);
    EXPECT_EQ(result.unknown_precision, .5);
    EXPECT_EQ(result.unknown_false_acceptance, .5);
    EXPECT_EQ(result.sulfur_unknown_recall, 1.);

    const auto & carbon = result.per_element[0];
    EXPECT_EQ(carbon.support, 2u);
    EXPECT_EQ(carbon.true_positive, 1u);
    EXPECT_EQ(carbon.true_negative, 3u);
    EXPECT_EQ(carbon.false_positive, 1u);
    EXPECT_EQ(carbon.false_negative, 1u);
    EXPECT_EQ(carbon.recall, .5);
    EXPECT_EQ(carbon.precision, .5);
    EXPECT_EQ(carbon.balanced_accuracy, .625);
    EXPECT_EQ(carbon.accuracy, 4. / 6.);
}

TEST(ClassificationEvaluation, KeepsZeroDenominatorsUndefined)
{
    const ClassificationOutcome outcomes[]{{Element::CARBON, {}, PredictionStatus::Unavailable}};
    const auto result = EvaluateClassification(outcomes);
    EXPECT_EQ(result.per_element[0].recall, 0.);
    EXPECT_FALSE(result.per_element[0].balanced_accuracy);
    EXPECT_FALSE(result.per_element[1].recall);
    EXPECT_FALSE(result.per_element[1].precision);
    EXPECT_FALSE(result.per_element[1].accuracy);
    EXPECT_FALSE(result.unknown_recall);
    EXPECT_FALSE(result.unknown_precision);
    EXPECT_FALSE(result.sulfur_unknown_recall);
    EXPECT_EQ(result.known_coverage, 0.);
    EXPECT_EQ(result.known_effective_accuracy, 0.);
    EXPECT_FALSE(EvaluateClassification({}).known_coverage);
}

TEST(ClassificationEvaluation, PartitionsOutputByTheModelMainChainPredicate)
{
    using enum PredictionStatus;
    const std::array atoms_by_spot{
        std::pair{Spot::CA, Element::CARBON}, std::pair{Spot::P, Element::PHOSPHORUS},
        std::pair{Spot::O5p, Element::OXYGEN}, std::pair{Spot::CB, Element::CARBON},
        std::pair{Spot::OXT, Element::OXYGEN}, std::pair{Spot::UNK, Element::SULFUR},
        std::pair{Spot::N, Element::UNK}, std::pair{Spot::UNK, Element::UNK}};
    std::vector<std::unique_ptr<AtomObject>> atoms;
    for (std::size_t i = 0; i < atoms_by_spot.size(); ++i)
    {
        auto atom = std::make_unique<AtomObject>();
        atom->SetSerialID(static_cast<int>(i + 1));
        atom->SetSpot(atoms_by_spot[i].first);
        atom->SetElement(atoms_by_spot[i].second);
        atoms.push_back(std::move(atom));
    }
    const ModelObject model(std::move(atoms));
    const ElementPrediction predictions[]{
        {.serial = 1, .element = 0, .status = Predicted}, {.serial = 2, .status = Unknown},
        {.serial = 3, .status = Ambiguous}, {.serial = 4, .status = Unknown},
        {.serial = 5, .element = 1, .status = Predicted}, {.serial = 6, .status = Unavailable},
        {.serial = 7, .status = Ambiguous}, {.serial = 8, .status = Unknown}};

    const auto result = EvaluateClassificationByChain(model, predictions);
    EXPECT_EQ(result.main_chain.confusion[0][0], 1u);
    EXPECT_EQ(result.main_chain.confusion[3][3], 1u);
    EXPECT_EQ(result.main_chain.confusion[2][4], 1u);
    EXPECT_EQ(result.side_chain.confusion[0][3], 1u);
    EXPECT_EQ(result.side_chain.confusion[2][1], 1u);
    EXPECT_EQ(result.side_chain.confusion[3][5], 1u);
    EXPECT_EQ(result.main_chain.labeled_count, 3u);
    EXPECT_EQ(result.side_chain.labeled_count, 3u);
    EXPECT_EQ(result.main_chain.excluded_label_count, 1u);
    EXPECT_EQ(result.side_chain.excluded_label_count, 1u);
    EXPECT_EQ(result.all.labeled_count, 6u);
    EXPECT_EQ(result.all.excluded_label_count, 2u);
    for (std::size_t truth = 0; truth < result.all.confusion.size(); ++truth)
        for (std::size_t decision = 0; decision < result.all.confusion[truth].size(); ++decision)
            EXPECT_EQ(result.all.confusion[truth][decision],
                result.main_chain.confusion[truth][decision] + result.side_chain.confusion[truth][decision]);

    const auto only_main = EvaluateClassificationByChain(model, std::span{predictions}.first(3));
    EXPECT_EQ(only_main.side_chain.labeled_count, 0u);
    EXPECT_FALSE(only_main.side_chain.known_effective_accuracy);
    EXPECT_FALSE(only_main.side_chain.unknown_recall);
}

} // namespace
} // namespace rhbm_gem::core::classifier
