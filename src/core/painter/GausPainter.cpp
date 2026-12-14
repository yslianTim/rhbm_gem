#include <rhbm_gem/core/PainterFunctions.hpp>

#include <rhbm_gem/data/object/ModelAnalysisView.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/BondObject.hpp>
#include <rhbm_gem/data/object/ChemicalComponentEntry.hpp>
#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/ComponentHelper.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/GlobalEnumClass.hpp>
#include <rhbm_gem/utils/domain/AtomKeySystem.hpp>
#include <rhbm_gem/utils/domain/KeyPacker.hpp>
#include <rhbm_gem/utils/domain/StringHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>
#include <rhbm_gem/utils/math/ArrayHelper.hpp>
#include <rhbm_gem/utils/hrl/LocalPotentialSeries.hpp>

#include "data/detail/AtomClassifier.hpp"
#include "detail/PotentialPlotBuilder.hpp"
#include "detail/GroupPlotData.hpp"
#include "detail/PainterModelValidation.hpp"
#include "detail/PainterStyle.hpp"

#ifdef HAVE_ROOT
#include <rhbm_gem/utils/domain/ROOTHelper.hpp>
#include <TStyle.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TGraphErrors.h>
#include <TGraph2DErrors.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <TColor.h>
#include <TMarker.h>
#include <TAxis.h>
#include <TH2.h>
#include <TF1.h>
#include <TLine.h>
#include <TH3F.h>
#include <TH1.h>
#endif

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace rhbm_gem {

namespace {

size_t CountOutlierAtoms(
    const ModelAnalysisView & analysis_view,
    GroupKey group_key)
{
    size_t outlier_count{ 0 };
    for (auto * atom : analysis_view.GetAtomObjectList(group_key))
    {
        const auto & result{
            AtomLocalPotentialView::For(*atom).GetGroupMemberResult()
        };
        if (result.has_value() && result->is_outlier)
        {
            outlier_count++;
        }
    }
    return outlier_count;
}

} // namespace

class GausPainter
{
    std::vector<ModelObject *> m_model_object_list;
    std::string m_folder_path{ "./" };

public:
    GausPainter(
        const core::ModelObjectList & model_objects,
        const std::string & output_folder);
    void Run();

private:
    void AddModel(ModelObject & data_object);
    void PaintPeeledResponseMainChain(ModelObject * model_object, const std::string & name);
    void PaintLocalGausSummary(ModelObject * model_object, const std::string & name);
    void PaintGroupGausSummary(ModelObject * model_object, const std::string & name);
    void PaintGroupSamplingAndPeelingComparison(ModelObject * model_object, const std::string & name);
    void PaintGroupPeeledResponseAminoAcidMainChainComponent(ModelObject * model_object, const std::string & name);
#ifdef HAVE_ROOT
    void PaintGroupGausScatterPlot(ModelObject * model_object, const std::string & name,
        const painter_internal::MainChainGroupPlotData & groups);
    void PaintGroupGausAminoAcidMainChainComponent(ModelObject * model_object, const std::string & name,
        const painter_internal::MainChainGroupPlotData & groups);
    void RemodelFrameInPad(::TH2 * frame, ::TPad * pad, double x_tick_length, double y_tick_length);
    std::unique_ptr<::TPaveText> CreateDataInfoPaveText(ModelObject * model_object) const;
    std::unique_ptr<::TPaveText> CreateResolutionPaveText(ModelObject * model_object) const;
#endif
};

GausPainter::GausPainter(
    const core::ModelObjectList & model_objects,
    const std::string & output_folder) :
    m_folder_path{ path_helper::EnsureTrailingSlash(output_folder) }
{
    for (auto * model_object : model_objects)
    {
        AddModel(*model_object);
    }
}

void GausPainter::AddModel(ModelObject & data_object)
{
    painter_internal::RequireGroupedAnalyzedModel(data_object, "GausPainter");
    m_model_object_list.push_back(&data_object);
}

void GausPainter::Run()
{
    Logger::Log(LogLevel::Info, "GausPainter::Run() called.");
    Logger::Log(LogLevel::Info, "Folder path: " + m_folder_path);
    Logger::Log(LogLevel::Info, "Number of atom objects to be painted: "
                + std::to_string(m_model_object_list.size()));

    for (auto model_object : m_model_object_list)
    {
        auto label{ painter_internal::BuildPainterOutputLabel(*model_object) };

#ifdef HAVE_ROOT
        const auto groups{ painter_internal::CollectMainChainGroupPlotPoints(*model_object) };
        PaintGroupGausScatterPlot(model_object, "group_gaus_scatter_"+ label, groups);
#endif
        PaintPeeledResponseMainChain(model_object, "peeled_response_main_chain_"+ label);
        PaintLocalGausSummary(model_object, "local_gaus_summary_"+ label);
        PaintGroupGausSummary(model_object, "group_gaus_summary_"+ label);
        PaintGroupSamplingAndPeelingComparison(model_object, "group_fitting_comparison_"+ label);
        PaintGroupPeeledResponseAminoAcidMainChainComponent(model_object, "group_peeled_response_amino_acid_main_chain_component_"+ label);
#ifdef HAVE_ROOT
        PaintGroupGausAminoAcidMainChainComponent(model_object, "group_gaus_amino_acid_main_chain_component_"+ label, groups);
#endif
    }
}

void GausPainter::PaintPeeledResponseMainChain(ModelObject * model_object, const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintPeeledResponseMainChain");

    #ifdef HAVE_ROOT
    auto entry_iter{ model_object->GetAnalysisView() };
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };
    const int col_size{ 4 };
    const int row_size{ 1 };
    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);

    auto canvas{ root_helper::CreateCanvas("test","", 1000, 350) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::SetCanvasPartition(canvas.get(), col_size, row_size, 0.10f, 0.02f, 0.20f, 0.20f, 0.01f, 0.01f);
    root_helper::PrintCanvasOpen(canvas.get(), file_path);

    const size_t main_chain_element_size{ 4 };

    std::vector<AtomObject *> atom_list[main_chain_element_size];
    std::unique_ptr<TH2D> peeled_response_hist[main_chain_element_size];
    std::unique_ptr<TF1> gaus_function[main_chain_element_size];
    double amplitude_prior[main_chain_element_size];
    double width_prior[main_chain_element_size];
    double offset_prior[main_chain_element_size];
    std::vector<AtomObject *> range_atom_list;
    range_atom_list.reserve(model_object->GetSelectedAtomCount());
    for (size_t k = 0; k < main_chain_element_size; k++)
    {
        const auto atom_key{ static_cast<AtomKey>(data_internal::GetMainChainSpot(k)) };
        atom_list[k] = PotentialPlotBuilder::CollectComponentAtomMembers(entry_iter, atom_key);
        range_atom_list.insert(range_atom_list.end(), atom_list[k].begin(), atom_list[k].end());
        const auto average_prior{
            PotentialPlotBuilder::ComputeComponentAtomAveragePrior(entry_iter, atom_key)
        };
        if (!average_prior) continue;
        gaus_function[k] = plot_builder->CreateComponentAtomAverageGausFunctionPrior(atom_key);
        amplitude_prior[k] = average_prior->GetDisplayParameter(0);
        width_prior[k] = average_prior->GetDisplayParameter(1);
        offset_prior[k] = average_prior->GetModel().GetOffset();
    }

    auto x_min{ 0.0 };
    auto x_max{ 2.0 };
    const auto [y_min, y_max]{
        painter_internal::ComputePeeledResponsePlotRange(range_atom_list, x_min, x_max)
    };
    auto line_ref{ root_helper::CreateLine(x_min + 0.01, 0.0, x_max - 0.01, 0.0) };

    std::unique_ptr<TH2> frame[col_size][row_size];
    std::unique_ptr<TPaveText> element_text[col_size];
    std::unique_ptr<TPaveText> result_text[col_size];
    for (int i = 0; i < col_size; i++)
    {
        for (int j = 0; j < row_size; j++)
        {
            root_helper::FindPadInCanvasPartition(canvas.get(), i, j);
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
            root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
            auto x_factor{ root_helper::GetPadXfactorInCanvasPartition(canvas.get(), gPad) };
            auto y_factor{ root_helper::GetPadYfactorInCanvasPartition(canvas.get(), gPad) };
            frame[i][j] = root_helper::CreateHist2D(Form("hist_%d_%d", i, j),"", 100, x_min + 0.01, x_max - 0.01, 100, y_min, y_max);
            root_helper::SetAxisTitleAttribute(frame[i][j]->GetXaxis(), 0.0f);
            root_helper::SetAxisLabelAttribute(frame[i][j]->GetXaxis(), 35.0f, 0.005f, 133);
            root_helper::SetAxisTickAttribute(frame[i][j]->GetXaxis(), static_cast<float>(y_factor*0.05/x_factor), 505);
            root_helper::SetAxisTitleAttribute(frame[i][j]->GetYaxis(), 40.0f, 1.2f);
            root_helper::SetAxisLabelAttribute(frame[i][j]->GetYaxis(), 35.0f, 0.01f, 133);
            root_helper::SetAxisTickAttribute(frame[i][j]->GetYaxis(), static_cast<float>(x_factor*0.05/y_factor), 506);
            root_helper::SetLineAttribute(frame[i][j].get(), 1, 0);
            frame[i][j]->SetStats(0);
            frame[i][j]->GetXaxis()->SetTitle("");
            frame[i][j]->GetYaxis()->SetTitle("Peeled Response");
            frame[i][j]->Draw();

            peeled_response_hist[i] = plot_builder->CreateDistanceToPeeledResponseHistogram(
                atom_list[i], 10, x_min, x_max, 500, y_min, y_max);
            root_helper::SetLineAttribute(peeled_response_hist[i].get(), 1, 1, kAzure-7, 0.5f);
            root_helper::SetFillAttribute(peeled_response_hist[i].get(), 1001, kAzure-7, 0.3f);
            peeled_response_hist[i]->Draw("CANDLE3 SAME");

            root_helper::SetLineAttribute(line_ref.get(), 2, 1, kBlack);
            line_ref->Draw();

            if (gaus_function[i])
            {
                root_helper::SetLineAttribute(gaus_function[i].get(), 2, 2, kRed);
                gaus_function[i]->Draw("SAME");
            }

            element_text[i] = root_helper::CreatePaveText(0.70, 0.75, 0.99, 0.99, "nbNDC ARC", true);
            root_helper::SetPaveTextDefaultStyle(element_text[i].get());
            root_helper::SetPaveAttribute(element_text[i].get(), 0, 0.2);
            root_helper::SetTextAttribute(element_text[i].get(), 40.0f, 103, 22);
            root_helper::SetFillAttribute(element_text[i].get(), 1001, painter_internal::GetMainChainElementColor(static_cast<size_t>(i)), 0.5f);
            element_text[i]->AddText(painter_internal::GetMainChainElementLabel(static_cast<size_t>(i)).data());
            element_text[i]->Draw();

            result_text[i] = root_helper::CreatePaveText(0.05, 0.08, 0.95, 0.25, "nbNDC", true);
            root_helper::SetPaveTextDefaultStyle(result_text[i].get());
            root_helper::SetTextAttribute(result_text[i].get(), 14.0f, 133, 22, 0.0, kRed);
            root_helper::SetFillAttribute(result_text[i].get(), 4000);
            if (gaus_function[i]) result_text[i]->AddText(
                Form("#font[2]{A} = %.2f ; #tau = %.2f ; C = %.2f",
                    amplitude_prior[i], width_prior[i], offset_prior[i]));
            else result_text[i]->AddText("Group prior unavailable");
            result_text[i]->Draw();
        }
    }

    canvas->cd();
    auto pad_title{ root_helper::CreatePad("pad_title","", 0.00, 0.80, 1.00, 1.00) };
    root_helper::SetPadDefaultStyle(pad_title.get());
    pad_title->Draw();
    pad_title->cd();

    auto subtitle1_text{ root_helper::CreatePaveText(0.10, 0.10, 0.25, 0.90, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(subtitle1_text.get());
    root_helper::SetPaveAttribute(subtitle1_text.get(), 0, 0.2);
    root_helper::SetFillAttribute(subtitle1_text.get(), 1001, kAzure-7);
    root_helper::SetTextAttribute(subtitle1_text.get(), 40.0f, 133, 22, 0.0, kYellow-10);
    subtitle1_text->AddText(Form("%.2f #AA", model_object->GetResolution()));
    subtitle1_text->Draw();

    auto subtitle2_text{ root_helper::CreatePaveText(0.26, 0.10, 0.45, 0.90, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(subtitle2_text.get());
    root_helper::SetPaveAttribute(subtitle2_text.get(), 0, 0.2);
    root_helper::SetFillAttribute(subtitle2_text.get(), 1001, kAzure-7, 0.5f);
    root_helper::SetTextAttribute(subtitle2_text.get(), 35.0f, 103, 22);
    subtitle2_text->AddText(Form("PDB-%s", model_object->GetPdbID().data()));
    subtitle2_text->Draw();

    auto subtitle3_text{ root_helper::CreatePaveText(0.46, 0.10, 0.68, 0.90, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(subtitle3_text.get());
    root_helper::SetPaveAttribute(subtitle3_text.get(), 0, 0.2);
    root_helper::SetFillAttribute(subtitle3_text.get(), 1001, kAzure-7, 0.5f);
    root_helper::SetTextAttribute(subtitle3_text.get(), 35.0f, 103, 22);
    subtitle3_text->AddText(model_object->GetEmdID().data());
    subtitle3_text->Draw();

    auto legend{ root_helper::CreateLegend(0.69, 0.10, 0.99, 0.90, false) };
    root_helper::SetLegendDefaultStyle(legend.get());
    root_helper::SetFillAttribute(legend.get(), 4000);
    root_helper::SetTextAttribute(legend.get(), 25.0f, 133, 12, 0.0);
    legend->SetMargin(0.15f);
    for (const auto & prior : gaus_function)
    {
        if (!prior) continue;
        legend->AddEntry(prior.get(),"Mean Group Prior", "l");
        break;
    }
    for (const auto & hist : peeled_response_hist)
    {
        if (hist->GetEntries() == 0.0) continue;
        legend->AddEntry(hist.get(),"Peeled responses", "l");
        break;
    }
    legend->Draw();

    canvas->cd();
    auto pad_bottom{ root_helper::CreatePad("pad_bottom","", 0.10, 0.00, 0.98, 0.11) };
    root_helper::SetPadDefaultStyle(pad_bottom.get());
    pad_bottom->Draw();
    pad_bottom->cd();
    auto x_title_text{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC", false) };
    root_helper::SetPaveTextDefaultStyle(x_title_text.get());
    root_helper::SetFillAttribute(x_title_text.get(), 4000);
    root_helper::SetTextAttribute(x_title_text.get(), 35.0f, 133, 22);
    x_title_text->AddText("Radial Distance #[]{#AA}");
    x_title_text->Draw();

    root_helper::PrintCanvasPad(canvas.get(), file_path);
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
    #endif
}

#ifdef HAVE_ROOT
namespace {

enum class GroupPlotFeature
{
    Amplitude, Width, Charge, RelativeMagnitude, RelativeWidth, ChargeFraction,
    NeighborDistanceSum, ClosestNeighborDistance
};

const char * GroupFeatureTitle(GroupPlotFeature feature)
{
    constexpr std::array titles{
        "Amplitude #font[2]{A}", "Width #font[2]{#tau}", "Charge #font[2]{C}",
        "Relative Integrated Magnitude", "Relative Width", "Signed Integrated Charge Fraction",
        "Normalized Neighbor Distance Sum", "Closest Neighbor Distance #[]{#AA}"
    };
    return titles.at(static_cast<std::size_t>(feature));
}

} // namespace

void GausPainter::PaintGroupGausScatterPlot(ModelObject * model_object, const std::string & name,
    const painter_internal::MainChainGroupPlotData & groups)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintGroupGausScatterPlot");

    using enum GroupPlotFeature;
    constexpr std::array axes{
        std::pair{Amplitude, Width}, std::pair{Charge, Amplitude}, std::pair{Charge, Width},
        std::pair{RelativeMagnitude, RelativeWidth}, std::pair{ChargeFraction, RelativeMagnitude},
        std::pair{ChargeFraction, RelativeWidth}, std::pair{NeighborDistanceSum, ClosestNeighborDistance}
    };
    const auto & spot_list{ painter_internal::kMainChainGroupSpots };
    const auto & group_key_list_map{ groups.keys_by_spot };
    PotentialPlotBuilder plot_builder{model_object};

    gStyle->SetLineScalePS(3.0);
    gStyle->SetGridColor(kGray);

    auto canvas{ root_helper::CreateCanvas("test","", 1000, 1000) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);

    const int pad_size{ 5 };
    
    std::unique_ptr<TPad> pad[pad_size];
    pad[0] = root_helper::CreatePad("pad0","", 0.00, 0.90, 1.00, 1.00); // The title pad
    pad[1] = root_helper::CreatePad("pad1","", 0.00, 0.00, 0.80, 0.70); // The main pad
    pad[2] = root_helper::CreatePad("pad2","", 0.00, 0.70, 0.80, 0.90); // The top pad
    pad[3] = root_helper::CreatePad("pad3","", 0.80, 0.00, 1.00, 0.70); // The right pad
    pad[4] = root_helper::CreatePad("pad4","", 0.80, 0.70, 1.00, 0.90); // The legend pad

    for (const auto & [x_feature, y_feature] : axes)
    {
        const bool raw{ x_feature <= Charge };
        const bool geometry{ x_feature == NeighborDistanceSum };
        std::map<Spot, std::unique_ptr<TGraph>> correlation_graph_map;
        std::vector<double> x_array, y_array;
        x_array.reserve(group_key_list_map.at(Spot::CA).size()*4);
        y_array.reserve(group_key_list_map.at(Spot::CA).size()*4);
        for (const auto & [spot, group_key_list] : group_key_list_map)
        {
            std::unique_ptr<TGraph> correlation_graph;
            if (raw)
            {
                correlation_graph = plot_builder.CreateAtomGausEstimateScatterGraph(group_key_list,
                    static_cast<int>(x_feature), static_cast<int>(y_feature));
            }
            else
            {
                correlation_graph = std::make_unique<TGraph>();
                for (const auto & point : groups.points)
                {
                    if (point.spot != spot) continue;
                    if (geometry && point.geometry)
                        correlation_graph->AddPoint((*point.geometry)[0], (*point.geometry)[1]);
                    if (!geometry && point.signal)
                    {
                        const auto x = static_cast<std::size_t>(x_feature) - static_cast<std::size_t>(RelativeMagnitude);
                        const auto y = static_cast<std::size_t>(y_feature) - static_cast<std::size_t>(RelativeMagnitude);
                        correlation_graph->AddPoint((*point.signal)[x], (*point.signal)[y]);
                    }
                }
            }
            for (int p = 0; p < correlation_graph->GetN(); p++)
            {
                x_array.emplace_back(correlation_graph->GetPointX(p));
                y_array.emplace_back(correlation_graph->GetPointY(p));
            }
            auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
            auto spot_marker{ painter_internal::GetMainChainSpotOpenMarker(spot) };
            auto spot_line{ painter_internal::GetMainChainSpotLineStyle(spot) };
            root_helper::SetMarkerAttribute(correlation_graph.get(), spot_marker, 1.5f, spot_color);
            root_helper::SetLineAttribute(correlation_graph.get(), spot_line, 1, spot_color);
            correlation_graph_map[spot] = std::move(correlation_graph);
        }

        auto x_range{ painter_internal::ComputePlotRange(x_array, 0.2, raw ? 1.0 : 0.1) };
        double x_min{ std::get<0>(x_range) };
        double x_max{ std::get<1>(x_range) };

        auto y_range{ painter_internal::ComputePlotRange(y_array, 0.2, 0.1) };
        double y_min{ std::get<0>(y_range) };
        double y_max{ std::get<1>(y_range) };

        std::map<Spot, std::unique_ptr<TH2D>> hist_right_map;
        std::map<Spot, std::unique_ptr<TH2D>> hist_top_map;
        auto spot_count{ spot_list.size() };
        std::vector<std::string> spot_label_list;
        spot_label_list.reserve(spot_count);
        for (size_t i = 0; i < spot_count; i++)
        {
            auto spot{ spot_list.at(i) };
            auto spot_label{ painter_internal::GetMainChainSpotLabel(spot) };
            auto x_value{ static_cast<double>(i) };
            spot_label_list.emplace_back(spot_label);
            std::string name_x{ "x_hist_"+ spot_label };
            std::string name_y{ "y_hist_"+ spot_label };
            auto x_hist{
                root_helper::CreateHist2D(
                    name_x.data(),"",
                    static_cast<int>(spot_count), -0.5, static_cast<int>(spot_count)-0.5,
                    100, std::get<0>(y_range), std::get<1>(y_range))
            };
            auto y_hist{
                root_helper::CreateHist2D(
                    name_y.data(),"",
                    100, std::get<0>(x_range), std::get<1>(x_range),
                    static_cast<int>(spot_count), -0.5, static_cast<int>(spot_count)-0.5)
            };
            for (int p = 0; p < correlation_graph_map.at(spot)->GetN(); p++)
            {
                x_hist->Fill(x_value, correlation_graph_map.at(spot)->GetPointY(p));
                y_hist->Fill(correlation_graph_map.at(spot)->GetPointX(p), x_value);
            }
            auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
            root_helper::SetLineAttribute(x_hist.get(), 1, 1, spot_color);
            root_helper::SetLineAttribute(y_hist.get(), 1, 1, spot_color);
            root_helper::SetFillAttribute(x_hist.get(), 1001, spot_color, 0.3f);
            root_helper::SetFillAttribute(y_hist.get(), 1001, spot_color, 0.3f);
            x_hist->SetBarWidth(0.6f);
            y_hist->SetBarWidth(0.6f);
            hist_right_map[spot] = std::move(x_hist);
            hist_top_map[spot] = std::move(y_hist);
        }

        canvas->cd();
        for (int i = 0; i < pad_size; i++)
        {
            root_helper::SetPadDefaultStyle(pad[i].get());
            pad[i]->Draw();
        }

        pad[0]->cd();
        auto title_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC ARC", false) };
        root_helper::SetPaveTextMarginInCanvas(gPad, title_text.get(), 0.04, 0.04, 0.01, 0.01);
        root_helper::SetPaveTextDefaultStyle(title_text.get());
        root_helper::SetPaveAttribute(title_text.get(), 0, 0.2);
        root_helper::SetLineAttribute(title_text.get(), 1, 0);
        root_helper::SetFillAttribute(title_text.get(), 1001, kAzure-7);
        root_helper::SetTextAttribute(title_text.get(), 50.0f, 23, 22, 0.0, kYellow-10);
        title_text->AddText(raw ? "Group-Based Main-Chain Scatter Plot" : geometry ?
            "Group-Based Local Geometry Scatter Plot" : "Group-Based Signal Feature Scatter Plot");
        title_text->Draw();

        pad[1]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.15, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        auto frame_main{ root_helper::CreateHist2D("frame","", 500, x_min, x_max, 500, y_min, y_max) };
        RemodelFrameInPad(frame_main.get(), pad[1].get(), 0.03, 0.015);
        root_helper::SetAxisTitleAttribute(frame_main->GetXaxis(), 50.0f, 1.1f);
        root_helper::SetAxisTitleAttribute(frame_main->GetYaxis(), 50.0f, 1.4f);
        root_helper::SetAxisLabelAttribute(frame_main->GetXaxis(), 45.0f, 0.01f);
        root_helper::SetAxisLabelAttribute(frame_main->GetYaxis(), 45.0f, 0.01f);
        frame_main->SetStats(0);
        frame_main->GetXaxis()->SetTitle(GroupFeatureTitle(x_feature));
        frame_main->GetYaxis()->SetTitle(GroupFeatureTitle(y_feature));
        frame_main->GetXaxis()->CenterTitle();
        frame_main->GetYaxis()->CenterTitle();
        frame_main->Draw();
        for (auto & [spot, graph] : correlation_graph_map)
            if (raw || graph->GetN() > 0) graph->Draw(raw ? "P X0" : "P");

        pad[2]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.15, 0.01, 0.02, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        auto frame_top{ root_helper::CreateHist2D("frame1","", 500, x_min, x_max, 500, y_min, y_max) };
        RemodelFrameInPad(frame_top.get(), pad[2].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame_top->GetYaxis(), spot_label_list, 0.0, 22);
        root_helper::SetAxisTitleAttribute(frame_top->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame_top->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame_top->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame_top->GetYaxis(), 35.0f, 0.04f, 103);
        frame_top->GetXaxis()->SetLimits(x_min, x_max);
        frame_top->GetYaxis()->SetTitle(raw ? "Element" : "Spot");
        frame_top->Draw();
        for (auto & [spot, hist] : hist_top_map) hist->Draw("CANDLEY3 SAME");

        pad[3]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        auto frame_right{ root_helper::CreateHist2D("frame2","", 500, x_min, x_max, 500, y_min, y_max) };
        RemodelFrameInPad(frame_right.get(), pad[3].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame_right->GetXaxis(), spot_label_list, 0.0, -1);
        root_helper::SetAxisTitleAttribute(frame_right->GetXaxis(), 40.0f, 1.0f);
        root_helper::SetAxisTitleAttribute(frame_right->GetYaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame_right->GetXaxis(), 35.0f, 0.005f, 103);
        root_helper::SetAxisLabelAttribute(frame_right->GetYaxis(), 0.0f);
        frame_right->GetXaxis()->SetTitle(raw ? "Element" : "Spot");
        frame_right->Draw();
        for (auto & [spot, hist] : hist_right_map) hist->Draw("CANDLE3 SAME");

        pad[4]->cd();
        auto legend{ root_helper::CreateLegend(0.0, 0.0, 1.0, 1.0, false) };
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetTextAttribute(legend.get(), 40.0f, 133, 12);
        root_helper::SetFillAttribute(legend.get(), 4000);
        for (auto & [spot, graph] : correlation_graph_map)
        {
            legend->AddEntry(graph.get(),
                            Form("#font[102]{%s}",
                                ChemicalDataHelper::GetLabel(spot).data()), "p");
        }
        legend->Draw();

        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
}
#endif

void GausPainter::PaintLocalGausSummary(ModelObject * model_object, const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintLocalGausSummary");

    auto entry_iter{ model_object->GetAnalysisView() };
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };
    const auto component_key_list{ model_object->GetComponentKeyList() };
    auto show_outlier{ true };

    #ifdef HAVE_ROOT

    gStyle->SetLineScalePS(2.0);
    gStyle->SetGridColor(kGray);

    auto canvas{ root_helper::CreateCanvas("test","", 1500, 750) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    const int pad_size{ 5 };

    std::unique_ptr<TPad> pad[pad_size];
    pad[0] = root_helper::CreatePad("pad0","", 0.00, 0.80, 1.00, 1.00); // The title pad
    pad[1] = root_helper::CreatePad("pad1","", 0.00, 0.00, 0.55, 0.80); // The left pad
    pad[2] = root_helper::CreatePad("pad2","", 0.55, 0.00, 0.90, 0.60); // The bottom-middle pad
    pad[3] = root_helper::CreatePad("pad3","", 0.55, 0.60, 0.90, 0.80); // The top-middle pad
    pad[4] = root_helper::CreatePad("pad4","", 0.90, 0.00, 1.00, 0.60); // The bottom-right pad

    for (const auto component_key : component_key_list)
    {
        const auto * component_entry{ model_object->FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        const auto & component_atom_map{ component_entry->AtomEntries() };
        auto component_id{ component_entry->GetComponentId() };
        for (auto & [atom_key, atom_entry] : component_atom_map)
        {
            if (atom_entry.element_type == Element::HYDROGEN) continue;
            if (atom_entry.atom_id == "OXT") continue;
            auto group_key{ KeyPackerComponentAtomClass::Pack(component_key, atom_key) };
            if (!entry_iter.HasAtomGroupPrior(group_key)) continue;
            if (entry_iter.GetAtomObjectList(group_key).empty()) continue;

            auto amplitude_hist{ plot_builder->CreateAtomGausEstimateHistogram(group_key, 0) };
            auto width_hist{ plot_builder->CreateAtomGausEstimateHistogram(group_key, 1) };
            if (!amplitude_hist || !width_hist) continue;

            canvas->cd();
            for (int i = 0; i < pad_size; i++)
            {
                root_helper::SetPadDefaultStyle(pad[i].get());
                pad[i]->Draw();
            }

            pad[0]->cd();
            root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.01, 0.01);
            auto resolution_text{ CreateResolutionPaveText(model_object) };
            root_helper::SetPaveTextMarginInCanvas(gPad, resolution_text.get(), 0.83, 0.01, 0.02, 0.02);
            resolution_text->Draw();

            auto info_text{ CreateDataInfoPaveText(model_object) };
            root_helper::SetPaveTextMarginInCanvas(gPad, info_text.get(), 0.59, 0.18, 0.02, 0.02);
            info_text->Draw();

            auto component_text{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC ARC", false) };
            root_helper::SetPaveTextMarginInCanvas(gPad, component_text.get(), 0.01, 0.75, 0.02, 0.02);
            root_helper::SetPaveTextDefaultStyle(component_text.get());
            root_helper::SetPaveAttribute(component_text.get(), 0, 0.1);
            root_helper::SetFillAttribute(component_text.get(), 1001, kAzure-7);
            root_helper::SetTextAttribute(component_text.get(), 75.0f, 103, 22, 0.0, kYellow-10);
            component_text->AddText((component_id + "/" + atom_entry.atom_id).data());
            component_text->Draw();

            const auto [y_min, y_max]{
                painter_internal::ComputePeeledResponsePlotRange(entry_iter, {group_key}, 0.0, 2.0)
            };
            auto peeled_response_hist{
                plot_builder->CreateDistanceToPeeledResponseHistogram(group_key, 10, 0.0, 2.0, 500, y_min, y_max)
            };
            auto gaus_mean{ plot_builder->CreateAtomGroupGausFunctionMean(group_key) };
            auto gaus_prior{ plot_builder->CreateAtomGroupGausFunctionPrior(group_key) };
            auto legend{ root_helper::CreateLegend(0.26, 0.10, 0.55, 0.90, false) };
            root_helper::SetLegendDefaultStyle(legend.get());
            root_helper::SetFillAttribute(legend.get(), 4000);
            root_helper::SetTextAttribute(legend.get(), 35.0f, 133, 12, 0.0);
            legend->SetMargin(0.15f);
            if (gaus_prior) legend->AddEntry(gaus_prior.get(),"Group prior + Joint charge", "l");
            if (gaus_mean) legend->AddEntry(gaus_mean.get(),"Group mean + Joint charge", "l");
            legend->AddEntry(peeled_response_hist.get(),"Peeled response", "l");
            legend->Draw();

            pad[2]->cd();
            root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.12, 0.02);
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
            root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
            auto frame_scatter{ root_helper::CreateHist2D("hist_scatter","", 100, 0.0, 1.0, 100, 0.0, 1.0) };
            root_helper::SetAxisTitleAttribute(frame_scatter->GetXaxis(), 40.0f, 1.1f);
            root_helper::SetAxisTitleAttribute(frame_scatter->GetYaxis(), 40.0f, 1.3f);
            root_helper::SetAxisLabelAttribute(frame_scatter->GetXaxis(), 40.0f, 0.01f);
            root_helper::SetAxisLabelAttribute(frame_scatter->GetYaxis(), 40.0f, 0.01f);
            auto x_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.03, 0) };
            auto y_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.015, 1) };
            root_helper::SetAxisTickAttribute(frame_scatter->GetXaxis(), static_cast<float>(x_tick_length), 505);
            root_helper::SetAxisTickAttribute(frame_scatter->GetYaxis(), static_cast<float>(y_tick_length), 505);
            frame_scatter->GetXaxis()->SetTitle("Local Amplitude");
            frame_scatter->GetYaxis()->SetTitle("Local Width");
            frame_scatter->GetXaxis()->SetLimits(
                amplitude_hist->GetXaxis()->GetXmin(),
                amplitude_hist->GetXaxis()->GetXmax()
            );
            frame_scatter->GetYaxis()->SetLimits(
                width_hist->GetXaxis()->GetXmin(),
                width_hist->GetXaxis()->GetXmax()
            );
            frame_scatter->GetXaxis()->CenterTitle();
            frame_scatter->GetYaxis()->CenterTitle();
            frame_scatter->SetStats(0);
            frame_scatter->Draw();
            auto scatter_graph{ plot_builder->CreateAtomGausEstimateScatterGraph(group_key, 0, 1) };
            auto outlier_scatter_graph{ plot_builder->CreateAtomGausEstimateScatterGraph(group_key, 0, 1, true) };
            root_helper::SetMarkerAttribute(scatter_graph.get(), 24, 1.5, kAzure-7, 1.0f);
            root_helper::SetMarkerAttribute(outlier_scatter_graph.get(), 5, 1.5, kRed+1, 1.0f);
            scatter_graph->Draw("P");
            if (show_outlier == true) outlier_scatter_graph->Draw("P");

            pad[3]->cd();
            root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.02, 0.02);
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
            root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
            root_helper::SetAxisTitleAttribute(amplitude_hist->GetXaxis(), 0.0f);
            root_helper::SetAxisTitleAttribute(amplitude_hist->GetYaxis(), 40.0, 1.3f);
            root_helper::SetAxisLabelAttribute(amplitude_hist->GetXaxis(), 0.0f);
            root_helper::SetAxisLabelAttribute(amplitude_hist->GetYaxis(), 40.0, 0.01f);
            root_helper::SetAxisTickAttribute(amplitude_hist->GetXaxis(), 0.0f, 505);
            root_helper::SetAxisTickAttribute(amplitude_hist->GetYaxis(), static_cast<float>(y_tick_length), 505);
            root_helper::SetFillAttribute(amplitude_hist.get(), 1001, kAzure-7, 0.5f);
            amplitude_hist->GetYaxis()->SetTitle("Counts");
            amplitude_hist->GetYaxis()->CenterTitle();
            amplitude_hist->SetStats(0);
            amplitude_hist->Draw("BAR");

            pad[4]->cd();
            root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.12, 0.02);
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
            root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
            root_helper::SetAxisTitleAttribute(width_hist->GetXaxis(), 0.0f);
            root_helper::SetAxisTitleAttribute(width_hist->GetYaxis(), 40.0, 1.0f);
            root_helper::SetAxisLabelAttribute(width_hist->GetXaxis(), 0.0f);
            root_helper::SetAxisLabelAttribute(width_hist->GetYaxis(), 40.0, 0.01f);
            root_helper::SetAxisTickAttribute(width_hist->GetXaxis(), 0.0f, 505);
            root_helper::SetAxisTickAttribute(width_hist->GetYaxis(), static_cast<float>(y_tick_length), 505);
            root_helper::SetFillAttribute(width_hist.get(), 1001, kAzure-7, 0.5f);
            width_hist->GetYaxis()->SetTitle("Counts");
            width_hist->GetYaxis()->CenterTitle();
            width_hist->SetStats(0);
            width_hist->Draw("HBAR");

            pad[1]->cd();
            root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.12, 0.10);
            auto member_size{ entry_iter.GetAtomObjectList(group_key).size() };
            auto outlier_size{ CountOutlierAtoms(entry_iter, group_key) };

            auto frame{ root_helper::CreateHist2D("hist_0","", 100, 0.0, 1.0, 100, 0.0, 1.0) };
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
            root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
            root_helper::SetAxisTitleAttribute(frame->GetXaxis(), 50.0f, 0.75f);
            root_helper::SetAxisLabelAttribute(frame->GetXaxis(), 50.0f, 0.005f, 133);
            root_helper::SetAxisTickAttribute(frame->GetXaxis(), 0.06f, 505);
            root_helper::SetAxisTitleAttribute(frame->GetYaxis(), 60.0f, 1.25f);
            root_helper::SetAxisLabelAttribute(frame->GetYaxis(), 60.0f, 0.01f, 133);
            root_helper::SetAxisTickAttribute(frame->GetYaxis(), 0.03f, 506);
            root_helper::SetLineAttribute(frame.get(), 1, 0);
            frame->SetStats(0);
            frame->GetYaxis()->CenterTitle();
            frame->GetXaxis()->SetTitle("Radial Distance #[]{#AA}");
            frame->GetYaxis()->SetTitle("Peeled Response");
            auto x_min_tmp{ 0.01 };
            auto x_max_tmp{ 1.99 };
            frame->GetXaxis()->SetLimits(x_min_tmp, x_max_tmp);
            frame->GetYaxis()->SetLimits(y_min, y_max);
            frame->SetStats(0);
            frame->Draw();

            root_helper::SetLineAttribute(peeled_response_hist.get(), 1, 1, kAzure-7, 0.5f);
            root_helper::SetFillAttribute(peeled_response_hist.get(), 1001, kAzure-7, 0.3f);
            peeled_response_hist->Draw("CANDLE3 SAME");
            if (gaus_prior)
            {
                root_helper::SetLineAttribute(gaus_prior.get(), 2, 3, kRed);
                gaus_prior->Draw("SAME");
            }
            if (gaus_mean)
            {
                root_helper::SetLineAttribute(gaus_mean.get(), 3, 3, kBlue);
                gaus_mean->Draw("SAME");
            }

            auto result_text{ root_helper::CreatePaveText(0.02, 0.90, 1.00, 1.00, "nbNDC", false) };
            root_helper::SetPaveTextDefaultStyle(result_text.get());
            root_helper::SetTextAttribute(result_text.get(), 40.0f, 133, 12, 0.0, kRed);
            root_helper::SetFillAttribute(result_text.get(), 4000);
            auto amplitude_prior{
                entry_iter.GetAtomGroupPrior(group_key).GetDisplayParameter(0)
            };
            auto amplitude_error{
                entry_iter.GetAtomGroupPriorWithUncertainty(group_key).GetDisplayStandardDeviation(0)
            };
            auto width_prior{
                entry_iter.GetAtomGroupPrior(group_key).GetDisplayParameter(1)
            };
            auto width_error{
                entry_iter.GetAtomGroupPriorWithUncertainty(group_key).GetDisplayStandardDeviation(1)
            };
            auto offset_prior{ entry_iter.GetAtomGroupPrior(group_key).GetOffset() };
            result_text->AddText(Form(
                "#font[2]{#hat{A}} = %.2f #pm %.2f,  #hat{#tau} = %.2f #pm %.2f,  #hat{C}_{med} = %.2f",
                amplitude_prior, amplitude_error, width_prior, width_error, offset_prior));
            result_text->Draw();

            auto count_text{ root_helper::CreatePaveText(0.45, 0.75, 1.00, 0.90, "nbNDC", false) };
            root_helper::SetPaveTextDefaultStyle(count_text.get());
            root_helper::SetTextAttribute(count_text.get(), 40.0f, 133, 32, 0.0, kGray+1);
            root_helper::SetFillAttribute(count_text.get(), 4000);
            count_text->AddText(Form("Number of Members: %ld ", member_size));
            if (show_outlier == true)
            {
                count_text->AddText(Form("Group Outliers: #color[633]{%ld} ", outlier_size));
            }
            count_text->Draw();

            auto alpha_text{ root_helper::CreatePaveText(0.20, 0.10, 0.40, 0.40, "nbNDC", false) };
            root_helper::SetPaveTextDefaultStyle(alpha_text.get());
            root_helper::SetTextAttribute(alpha_text.get(), 50.0f, 133, 12, 0.0, kRed);
            root_helper::SetFillAttribute(alpha_text.get(), 4000);
            auto alpha_g{ entry_iter.GetAtomAlphaG(group_key) };
            alpha_text->AddText(Form("#alpha_{g} = %.1f", alpha_g));
            alpha_text->Draw();
            
            root_helper::PrintCanvasPad(canvas.get(), file_path);
        }
    }
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
    #endif
}

void GausPainter::PaintGroupGausSummary(ModelObject * model_object, const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintGroupGausSummary");

    auto entry_iter{ model_object->GetAnalysisView() };
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };
    const auto component_key_list{ model_object->GetComponentKeyList() };

    #ifdef HAVE_ROOT
    gStyle->SetLineScalePS(2.0);
    gStyle->SetGridColor(kGray);
    gStyle->SetEndErrorSize(5.0f);

    auto canvas{ root_helper::CreateCanvas("test","", 1500, 750) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    const int pad_size{ 6 };
    
    std::unique_ptr<TPad> pad[pad_size];
    std::unique_ptr<TH2> frame[pad_size];

    pad[0] = root_helper::CreatePad("pad0","", 0.00, 0.80, 1.00, 1.00); // The title pad
    pad[1] = root_helper::CreatePad("pad1","", 0.00, 0.00, 0.55, 0.45); // The bottom-left pad
    pad[2] = root_helper::CreatePad("pad2","", 0.00, 0.45, 0.55, 0.80); // The top-left pad
    pad[3] = root_helper::CreatePad("pad3","", 0.55, 0.00, 0.90, 0.60); // The bottom-middle pad
    pad[4] = root_helper::CreatePad("pad4","", 0.55, 0.60, 0.90, 0.80); // The top-middle pad
    pad[5] = root_helper::CreatePad("pad5","", 0.90, 0.00, 1.00, 0.60); // The bottom-right pad

    frame[0] = root_helper::CreateHist2D("hist_0","", 100, 0.0, 1.0, 100, 0.0, 1.0);
    frame[1] = root_helper::CreateHist2D("hist_1","", 100, 0.0, 1.0, 100, 0.0, 1.0);
    frame[2] = root_helper::CreateHist2D("hist_2","", 100, 0.0, 1.0, 100, 0.0, 1.0);
    frame[3] = root_helper::CreateHist2D("hist_3","", 100, 0.0, 1.0, 100, 0.0, 1.0);
    frame[4] = root_helper::CreateHist2D("hist_4","", 100, 0.0, 1.0, 100, 0.0, 1.0);
    frame[5] = root_helper::CreateHist2D("hist_5","", 100, 0.0, 1.0, 100, 0.0, 1.0);

    for (const auto component_key : component_key_list)
    {
        const auto * component_entry{ model_object->FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        if (component_entry->GetComponentType() == "non-polymer") continue;
        const auto & component_atom_map{ component_entry->AtomEntries() };
        auto component_id{ component_entry->GetComponentId() };
        std::map<Element, std::map<std::string, GroupKey>> group_key_list_map;
        std::map<Element, std::map<std::string, GroupKey>> helix_group_key_list_map;
        std::map<Element, std::map<std::string, GroupKey>> sheet_group_key_list_map;
        std::vector<std::string> atom_id_list;
        atom_id_list.reserve(component_atom_map.size());
        GroupKey group_key_tmp{ 0 };
        for (auto & [atom_key, atom_entry] : component_atom_map)
        {
            if (atom_entry.element_type == Element::HYDROGEN) continue;
            if (atom_entry.atom_id == "OXT") continue;
            if (atom_entry.atom_id == "OP3") continue;
            auto group_key{ KeyPackerComponentAtomClass::Pack(component_key, atom_key) };
            group_key_list_map[atom_entry.element_type].emplace(atom_entry.atom_id, group_key);
            if (group_key_tmp == 0) group_key_tmp = group_key;
            atom_id_list.emplace_back(atom_entry.atom_id);
        }
        if (!entry_iter.HasAtomGroup(group_key_tmp)) continue;

        std::map<Element, std::unique_ptr<TGraphErrors>> amplitude_graph_map;
        std::map<Element, std::unique_ptr<TGraphErrors>> width_graph_map;
        std::map<Element, std::unique_ptr<TGraphErrors>> correlation_graph_map;
        std::map<Element, std::unique_ptr<TH2D>> amplitude_hist_map;
        std::map<Element, std::unique_ptr<TH2D>> width_hist_map;
        std::vector<Element> element_list;
        std::vector<double> amplitude_array, width_array;
        amplitude_array.reserve(component_atom_map.size());
        width_array.reserve(component_atom_map.size());
        
        auto component_size{ entry_iter.GetAtomObjectList(group_key_tmp).size() };
        for (auto & [element, group_key_list] : group_key_list_map)
        {
            auto amplitude_graph{
                plot_builder->CreateAtomGausEstimateToAtomIdGraph(
                    group_key_list, atom_id_list, 0)
            };
            auto width_graph{
                plot_builder->CreateAtomGausEstimateToAtomIdGraph(
                    group_key_list, atom_id_list, 1)
            };
            std::vector<GroupKey> group_key_list_vector;
            group_key_list_vector.reserve(group_key_list.size());
            for (auto & [atom_id, group_key] : group_key_list)
            {
                group_key_list_vector.emplace_back(group_key);
            }
            auto correlation_graph{
                plot_builder->CreateAtomGausEstimateScatterGraph(group_key_list_vector, 0, 1)
            };
            for (int p = 0; p < amplitude_graph->GetN(); p++)
            {
                amplitude_array.push_back(amplitude_graph->GetPointY(p));
                width_array.push_back(width_graph->GetPointY(p));
            }
            auto component_color{ ChemicalDataHelper::GetDisplayColor(element) };
            short component_marker{ 53 };
            root_helper::SetMarkerAttribute(amplitude_graph.get(), component_marker, 1.5f, component_color);
            root_helper::SetMarkerAttribute(width_graph.get(), component_marker, 1.5f, component_color);
            root_helper::SetMarkerAttribute(correlation_graph.get(), component_marker, 1.5f, component_color);
            root_helper::SetLineAttribute(amplitude_graph.get(), 1, 1, component_color);
            root_helper::SetLineAttribute(width_graph.get(), 1, 1, component_color);
            root_helper::SetLineAttribute(correlation_graph.get(), 1, 1, component_color);

            amplitude_graph_map[element] = std::move(amplitude_graph);
            width_graph_map[element] = std::move(width_graph);
            correlation_graph_map[element] = std::move(correlation_graph);
            element_list.emplace_back(element);
        }

        auto scaling{ 0.3 };
        auto amplitude_range{ painter_internal::ComputePlotRange(amplitude_array, scaling) };
        auto width_range{ painter_internal::ComputePlotRange(width_array, scaling) };
        auto element_count{ element_list.size() };
        std::vector<std::string> element_label_list;
        element_label_list.reserve(element_count);
        for (size_t i = 0; i < element_count; i++)
        {
            auto element{ element_list.at(i) };
            auto element_label{ ChemicalDataHelper::GetLabel(element) };
            auto x_value{ static_cast<double>(i) };
            element_label_list.emplace_back(element_label);
            std::string name_amplitude{ "amplitude_hist_"+ element_label };
            std::string name_width{ "width_hist_"+ element_label };
            auto amplitude_hist{
                root_helper::CreateHist2D(
                    name_amplitude.data(),"",
                    100, std::get<0>(amplitude_range), std::get<1>(amplitude_range),
                    static_cast<int>(element_count), -0.5, static_cast<int>(element_count)-0.5)
            };
            auto width_hist{
                root_helper::CreateHist2D(
                    name_width.data(),"",
                    static_cast<int>(element_count), -0.5, static_cast<int>(element_count)-0.5,
                    100, std::get<0>(width_range), std::get<1>(width_range))
            };
            for (int p = 0; p < amplitude_graph_map.at(element)->GetN(); p++)
            {
                amplitude_hist->Fill(amplitude_graph_map.at(element)->GetPointY(p), x_value);
            }
            for (int p = 0; p < width_graph_map.at(element)->GetN(); p++)
            {
                width_hist->Fill(x_value, width_graph_map.at(element)->GetPointY(p));
            }
            auto element_color{ ChemicalDataHelper::GetDisplayColor(element) };
            root_helper::SetLineAttribute(amplitude_hist.get(), 1, 1, element_color);
            root_helper::SetLineAttribute(width_hist.get(), 1, 1, element_color);
            root_helper::SetFillAttribute(amplitude_hist.get(), 1001, element_color, 0.3f);
            root_helper::SetFillAttribute(width_hist.get(), 1001, element_color, 0.3f);
            amplitude_hist->SetBarWidth(0.6f);
            width_hist->SetBarWidth(0.6f);
            amplitude_hist_map[element] = std::move(amplitude_hist);
            width_hist_map[element] = std::move(width_hist);
        }

        canvas->cd();
        for (int i = 0; i < pad_size; i++)
        {
            root_helper::SetPadDefaultStyle(pad[i].get());
            pad[i]->Draw();
        }

        pad[0]->cd();
        auto component_text{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC ARC", false) };
        root_helper::SetPaveTextMarginInCanvas(gPad, component_text.get(), 0.01, 0.85, 0.02, 0.02);
        root_helper::SetPaveTextDefaultStyle(component_text.get());
        root_helper::SetPaveAttribute(component_text.get(), 0, 0.1);
        root_helper::SetFillAttribute(component_text.get(), 1001, kAzure-7);
        root_helper::SetTextAttribute(component_text.get(), 75.0f, 103, 22, 0.0, kYellow-10);
        component_text->AddText(component_entry->GetComponentId().data());
        component_text->Draw();

        auto component_info_text{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC", false) };
        root_helper::SetPaveTextMarginInCanvas(gPad, component_info_text.get(), 0.15, 0.53, 0.02, 0.02);
        root_helper::SetPaveTextDefaultStyle(component_info_text.get());
        root_helper::SetPaveAttribute(component_info_text.get(), 0);
        root_helper::SetFillAttribute(component_info_text.get(), 4000);
        root_helper::SetTextAttribute(component_info_text.get(), 30.0f, 133);
        auto component_name{ component_entry->GetComponentName() };
        string_helper::EraseCharFromString(component_name, '\"');
        component_info_text->AddText(component_name.data());
        component_info_text->AddText(("Formula: " + component_entry->GetComponentFormula()).data());
        component_info_text->AddText(Form("Number of members: %zu", component_size));
        component_info_text->Draw();

        auto info_text{ CreateDataInfoPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, info_text.get(), 0.59, 0.18, 0.02, 0.02);
        info_text->Draw();

        auto resolution_text{ CreateResolutionPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, resolution_text.get(), 0.83, 0.01, 0.02, 0.02);
        resolution_text->Draw();

        frame[0]->GetYaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));
        frame[1]->GetYaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[2]->GetYaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));
        frame[3]->GetXaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[4]->GetXaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[4]->GetYaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));

        pad[1]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.11, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[0].get(), pad[1].get(), 0.0, 0.015);
        painter_internal::RemodelAxisLabels(frame[0]->GetXaxis(), atom_id_list, 90.0, 12);
        root_helper::SetAxisTitleAttribute(frame[0]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[0]->GetYaxis(), 50.0f, 1.5f);
        root_helper::SetAxisLabelAttribute(frame[0]->GetXaxis(), 40.0f, 0.11f, 103, kCyan+3);
        root_helper::SetAxisLabelAttribute(frame[0]->GetYaxis(), 45.0f, 0.01f);
        frame[0]->GetYaxis()->SetTitle("Width");
        frame[0]->Draw();
        for (auto & [element, graph] : width_graph_map) graph->Draw("P");

        pad[2]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.02, 0.01);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[1].get(), pad[2].get(), 0.0, 0.015);
        painter_internal::RemodelAxisLabels(frame[1]->GetXaxis(), atom_id_list, 90.0, 12);
        root_helper::SetAxisTitleAttribute(frame[1]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[1]->GetYaxis(), 50.0f, 1.5f);
        root_helper::SetAxisLabelAttribute(frame[1]->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[1]->GetYaxis(), 45.0f, 0.01f);
        frame[1]->GetYaxis()->SetTitle("Amplitude");
        frame[1]->Draw();
        for (auto & [element, graph] : amplitude_graph_map) graph->Draw("P");

        pad[3]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[4].get(), pad[3].get(), 0.03, 0.015);
        root_helper::SetAxisTitleAttribute(frame[4]->GetXaxis(), 40.0f, 1.1f);
        root_helper::SetAxisTitleAttribute(frame[4]->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame[4]->GetXaxis(), 40.0f, 0.01f);
        root_helper::SetAxisLabelAttribute(frame[4]->GetYaxis(), 40.0f, 0.01f);
        auto x_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.03, 0) };
        auto y_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.015, 1) };
        root_helper::SetAxisTickAttribute(frame[4]->GetXaxis(), static_cast<float>(x_tick_length), 505);
        root_helper::SetAxisTickAttribute(frame[4]->GetYaxis(), static_cast<float>(y_tick_length), 505);
        frame[4]->GetXaxis()->SetTitle("Group Amplitude");
        frame[4]->GetYaxis()->SetTitle("Group Width");
        frame[4]->Draw("");
        for (auto & [element, graph] : correlation_graph_map) graph->Draw("P X0");

        pad[4]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.02, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[3].get(), pad[4].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame[3]->GetYaxis(), element_label_list, 0.0, -1);
        root_helper::SetAxisTitleAttribute(frame[3]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[3]->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame[3]->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[3]->GetYaxis(), 35.0f, 0.01f, 103);
        frame[3]->GetYaxis()->SetTitle("Element");
        frame[3]->Draw();
        for (auto & [element, hist] : amplitude_hist_map) hist->Draw("CANDLEY3 SAME");

        pad[5]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[2].get(), pad[5].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame[2]->GetXaxis(), element_label_list, 0.0, -1);
        root_helper::SetAxisTitleAttribute(frame[2]->GetXaxis(), 40.0f, 1.0f);
        root_helper::SetAxisTitleAttribute(frame[2]->GetYaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[2]->GetXaxis(), 35.0f, 0.005f, 103);
        root_helper::SetAxisLabelAttribute(frame[2]->GetYaxis(), 0.0f);
        frame[2]->GetXaxis()->SetTitle("Element");
        frame[2]->Draw();
        for (auto & [element, hist] : width_hist_map) hist->Draw("CANDLE3 SAME");
        
        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
    #endif
}

void GausPainter::PaintGroupSamplingAndPeelingComparison(
    ModelObject * model_object, const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintGroupSamplingAndPeelingComparison");

    auto entry_iter{ model_object->GetAnalysisView() };
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };
    const std::vector<Spot> spot_list{ Spot::CA, Spot::C, Spot::N, Spot::O };
    const auto & standard_residue_list{ ChemicalDataHelper::GetStandardAminoAcidList() };

    #ifdef HAVE_ROOT

    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);

    const int col_size{ 4 };
    const int row_size{ 3 };
    const double x_min{ 0.0 };
    const double x_max{ 2.0 };

    auto canvas{ root_helper::CreateCanvas("test","", 2000, 1500) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::SetCanvasPartition(
        canvas.get(), col_size, row_size, 0.10f, 0.02f, 0.10f, 0.12f, 0.01f, 0.01f
    );

    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    for (auto residue : standard_residue_list)
    {
        auto component_key{ static_cast<ComponentKey>(residue) };
        const auto * component_entry{ model_object->FindChemicalComponentEntry(component_key) };
        if (component_entry == nullptr) continue;
        auto component_id{ component_entry->GetComponentId() };

        std::vector<AtomObject *> atom_list[col_size];
        std::unique_ptr<TH2D> response_hist[col_size][row_size];
        std::unique_ptr<TF1> gaus_prior[col_size];
        double response_min{ std::numeric_limits<double>::infinity() };
        double response_max{ -std::numeric_limits<double>::infinity() };
        double neighbor_min{ std::numeric_limits<double>::infinity() };
        double neighbor_max{ -std::numeric_limits<double>::infinity() };
        for (int i = 0; i < col_size; i++)
        {
            const auto spot{ spot_list.at(static_cast<size_t>(i)) };
            size_t member_id;
            if (!data_internal::IsMainChainMember(spot, member_id)) continue;
            auto group_key{ data_internal::GetMainChainGroupKey(member_id, residue) };
            if (!entry_iter.HasAtomGroup(group_key)) continue;
            for (auto * atom : entry_iter.GetAtomObjectList(group_key))
            {
                if (!atom->GetSpecialAtomFlag()) atom_list[i].emplace_back(atom);
            }
            if (atom_list[i].empty()) continue;
            gaus_prior[i] = plot_builder->CreateAtomGroupGausFunctionPrior(group_key);
            for (const auto * atom : atom_list[i])
            {
                const auto entry{ AtomLocalPotentialView::For(*atom) };
                if (!entry.IsAvailable()) continue;
                const auto & peeling{ entry.GetPostFitPeeling() };
                if (!peeling) continue;
                for (const auto & sample : peeling->samples)
                {
                    const auto distance{ std::sqrt(sample.observation.squared_distance) };
                    if (distance < x_min || distance >= x_max) continue;
                    response_min = std::min(response_min, sample.observation.map_value);
                    response_max = std::max(response_max, sample.observation.map_value);
                    if (!sample.response) continue;
                    response_min = std::min(response_min, *sample.response);
                    response_max = std::max(response_max, *sample.response);
                    const auto neighbor{ sample.observation.map_value - *sample.response };
                    neighbor_min = std::min(neighbor_min, neighbor);
                    neighbor_max = std::max(neighbor_max, neighbor);
                }
            }
        }

        double y_min[row_size]{ 0.0 };
        double y_max[row_size]{ 0.0 };
        auto y_range{ painter_internal::ComputePlotRange(
            response_min <= response_max ? std::vector<double>{response_min, response_max} : std::vector<double>{}, 0.20) };
        y_min[0] = std::get<0>(y_range);
        y_max[0] = std::get<1>(y_range);
        y_min[1] = std::get<0>(y_range);
        y_max[1] = std::get<1>(y_range);
        auto neighbor_y_range{ painter_internal::ComputePlotRange(
            neighbor_min <= neighbor_max ? std::vector<double>{neighbor_min, neighbor_max} : std::vector<double>{}, 0.20) };
        y_min[2] = std::get<0>(neighbor_y_range);
        y_max[2] = std::get<1>(neighbor_y_range);

        std::unique_ptr<TH2> frame[col_size][row_size];
        std::unique_ptr<TPaveText> info_text[col_size][row_size];
        std::unique_ptr<TPaveText> result_text[col_size][row_size];
        for (int i = 0; i < col_size; i++)
        {
            auto spot{ spot_list.at(static_cast<size_t>(i)) };
            response_hist[i][0] = plot_builder->CreateDistanceToOriginalMapValueHistogram(
                atom_list[i], 10, x_min, x_max, 500, y_min[0], y_max[0]);
            response_hist[i][1] = plot_builder->CreateDistanceToPeeledResponseHistogram(
                atom_list[i], 10, x_min, x_max, 500, y_min[1], y_max[1]);
            response_hist[i][2] = plot_builder->CreateDistanceToNeighborContributionHistogram(
                atom_list[i], 10, x_min, x_max, 500, y_min[2], y_max[2]);
            for (int j = 0; j < row_size; j++)
            {
                root_helper::FindPadInCanvasPartition(canvas.get(), i, j);
                root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
                root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
                auto x_factor{ root_helper::GetPadXfactorInCanvasPartition(canvas.get(), gPad) };
                auto y_factor{ root_helper::GetPadYfactorInCanvasPartition(canvas.get(), gPad) };
                frame[i][j] = root_helper::CreateHist2D(Form("frame_%d_%d", i, j),"", 500, x_min + 0.01, x_max - 0.01, 500, y_min[row_size-j-1], y_max[row_size-j-1]);
                root_helper::SetAxisLabelAttribute(frame[i][j]->GetXaxis(), 60.0f, 0.01f, 133);
                root_helper::SetAxisTickAttribute(frame[i][j]->GetXaxis(), static_cast<float>(y_factor*0.08/x_factor), 505);
                root_helper::SetAxisLabelAttribute(frame[i][j]->GetYaxis(), 60.0f, 0.01f, 133);
                root_helper::SetAxisTickAttribute(frame[i][j]->GetYaxis(), static_cast<float>(x_factor*0.05/y_factor), 505);
                root_helper::SetLineAttribute(frame[i][j].get(), 1, 0);
                frame[i][j]->GetXaxis()->SetTitle("");
                frame[i][j]->GetYaxis()->SetTitle("");
                frame[i][j]->SetStats(0);
                frame[i][j]->Draw("");

                const auto & hist{ response_hist[i][row_size-j-1] };
                root_helper::SetLineAttribute(hist.get(), 1, 1, kAzure-7, 0.5f);
                root_helper::SetFillAttribute(hist.get(), 1001, kAzure-7, 0.3f);
                if (hist->GetEntries() > 0.0) hist->Draw("CANDLE3 SAME");

                if (j == row_size - 1)
                {
                    auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
                    info_text[i][j] = root_helper::CreatePaveText(0.80, 0.80, 0.99, 0.99, "nbNDC ARC", true);
                    root_helper::SetPaveTextDefaultStyle(info_text[i][j].get());
                    root_helper::SetPaveAttribute(info_text[i][j].get(), 0, 0.2);
                    root_helper::SetLineAttribute(info_text[i][j].get(), 1, 0);
                    root_helper::SetTextAttribute(info_text[i][j].get(), 50.0f, 103, 22);
                    root_helper::SetFillAttribute(info_text[i][j].get(), 1001, spot_color, 0.3f);
                    info_text[i][j]->AddText(painter_internal::GetMainChainSpotLabel(spot).data());
                    info_text[i][j]->Draw();
                }

                auto & prior{ gaus_prior[i] };
                if (prior) root_helper::SetLineAttribute(prior.get(), 2, 3, kRed);
                if (j == 1 && prior)
                {
                    result_text[i][j] = root_helper::CreatePaveText(0.11, 0.10, 0.95, 0.20, "nbNDC", true);
                    root_helper::SetPaveTextDefaultStyle(result_text[i][j].get());
                    root_helper::SetLineAttribute(result_text[i][j].get(), 1, 0);
                    root_helper::SetTextAttribute(result_text[i][j].get(), 30.0f, 133, 22, 0.0f, kRed);
                    root_helper::SetFillAttribute(result_text[i][j].get(), 4000);
                    result_text[i][j]->AddText(
                        Form("A = %.2f,   #tau = %.2f,   C = %.2f",
                            prior->GetParameter(0), prior->GetParameter(1), prior->GetParameter(2))
                    );
                    result_text[i][j]->Draw();
                    prior->Draw("SAME");
                }
            }
        }

        canvas->cd();
        auto pad_extra_0{ root_helper::CreatePad("pad_extra_0","", 0.00, 0.88, 1.00, 1.00) };
        pad_extra_0->Draw();
        pad_extra_0->cd();
        root_helper::SetPadDefaultStyle(pad_extra_0.get());
        root_helper::SetFillAttribute(pad_extra_0.get(), 4000);
        root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.01, 0.01);

        auto residue_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC ARC", false) };
        root_helper::SetPaveTextMarginInCanvas(gPad, residue_text.get(), 0.01, 0.91, 0.02, 0.01);
        root_helper::SetPaveTextDefaultStyle(residue_text.get());
        root_helper::SetFillAttribute(residue_text.get(), 1001, kAzure-7, 0.3f);
        root_helper::SetLineAttribute(residue_text.get(), 1, 3, kAzure-7);
        root_helper::SetTextAttribute(residue_text.get(), 70.0f, 133, 22);
        residue_text->AddText(component_id.data());
        residue_text->Draw();

        auto resolution_text{ CreateResolutionPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, resolution_text.get(), 0.10, 0.76, 0.02, 0.01);
        resolution_text->SetTextSize(90.0f);
        resolution_text->Draw();

        auto map_info_text{ CreateDataInfoPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, map_info_text.get(), 0.25, 0.53, 0.02, 0.01);
        map_info_text->SetTextSize(70.0f);
        map_info_text->Draw();

        auto legend{ root_helper::CreateLegend(0.50, 0.02, 1.00, 0.99, false) };
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetFillAttribute(legend.get(), 4000);
        root_helper::SetTextAttribute(legend.get(), 40.0f, 133, 12, 0.0);
        legend->SetMargin(0.25f);
        for (const auto & prior : gaus_prior)
        {
            if (!prior) continue;
            legend->AddEntry(prior.get(),"Group Prior", "l");
            break;
        }
        const char * response_label[row_size]{
            "Original map values (all contributors)",
            "Peeled response (individual target charge retained)",
            "Neighbor contribution (voxel minus peeled)"
        };
        for (int row = 0; row < row_size; row++)
        {
            for (const auto & column : response_hist)
            {
                if (column[row]->GetEntries() == 0.0) continue;
                legend->AddEntry(column[row].get(), response_label[row], "l");
                break;
            }
        }
        legend->Draw();

        canvas->cd();
        auto pad_extra_1{ root_helper::CreatePad("pad_extra_1","", 0.00, 0.10, 0.05, 0.88) };
        pad_extra_1->Draw();
        pad_extra_1->cd();
        root_helper::SetPadDefaultStyle(pad_extra_1.get());
        root_helper::SetFillAttribute(pad_extra_1.get(), 4000);
        auto y_title_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC", false) };
        root_helper::SetPaveTextDefaultStyle(y_title_text.get());
        root_helper::SetFillAttribute(y_title_text.get(), 4000);
        root_helper::SetTextAttribute(y_title_text.get(), 70.0f, 133, 22);
        y_title_text->AddText("Response (normalized map)");
        auto y_text{ y_title_text->GetLineWith("normalized") };
        y_text->SetTextAngle(90.0f);
        y_title_text->Draw();

        canvas->cd();
        auto pad_extra_2{ root_helper::CreatePad("pad_extra_2","", 0.10, 0.00, 0.98, 0.05) };
        pad_extra_2->Draw();
        pad_extra_2->cd();
        root_helper::SetPadDefaultStyle(pad_extra_2.get());
        root_helper::SetFillAttribute(pad_extra_2.get(), 4000);
        auto x_title_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC", false) };
        root_helper::SetPaveTextDefaultStyle(x_title_text.get());
        root_helper::SetFillAttribute(x_title_text.get(), 4000);
        root_helper::SetTextAttribute(x_title_text.get(), 70.0f, 133, 22);
        x_title_text->AddText("Radial Distance #[]{#AA}");
        x_title_text->Draw();

        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }

    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
    #endif
}

void GausPainter::PaintGroupPeeledResponseAminoAcidMainChainComponent(
    ModelObject * model_object, const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintGroupPeeledResponseAminoAcidMainChainComponent");

    auto entry_iter{ model_object->GetAnalysisView() };
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };
    const std::vector<Spot> spot_list{ Spot::CA, Spot::C, Spot::N, Spot::O };
    const auto & standard_residue_list{ ChemicalDataHelper::GetStandardAminoAcidList() };

    #ifdef HAVE_ROOT

    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);

    const int col_size{ 5 };
    const int row_size{ 4 };

    auto canvas{ root_helper::CreateCanvas("test","", 2000, 1500) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::SetCanvasPartition(
        canvas.get(), col_size, row_size, 0.10f, 0.02f, 0.10f, 0.12f, 0.01f, 0.01f
    );

    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    for (size_t k = 0; k < spot_list.size(); k++)
    {
        auto group_key_list{ data_internal::GetMainChainGroupKeyList(k) };
        for (auto it = group_key_list.begin(); it != group_key_list.end(); )
        {
            if (!entry_iter.HasAtomGroup(*it) || model_object->FindChemicalComponentEntry(
                    static_cast<ComponentKey>(data_internal::GetResidueFromGroupKey(*it))) == nullptr)
            {
                it = group_key_list.erase(it);
            }
            else
            {
                ++it;
            }
        }

        std::map<Residue, std::unique_ptr<TH2D>> peeled_response_hist_map;
        std::map<Residue, std::unique_ptr<TF1>> gaus_prior_map;
        std::map<Residue, std::unique_ptr<TF1>> gaus_mean_map;
        std::map<Residue, std::string> component_id_map;
        const auto [y_min, y_max]{
            painter_internal::ComputePeeledResponsePlotRange(entry_iter, group_key_list, 0.0, 2.0)
        };
        for (auto & group_key : group_key_list)
        {
            auto residue{ data_internal::GetResidueFromGroupKey(group_key) };
            auto component_key{ static_cast<ComponentKey>(residue) };
            const auto * component_entry{ model_object->FindChemicalComponentEntry(component_key) };
            if (component_entry == nullptr) continue;
            auto component_id{ component_entry->GetComponentId() };
            component_id_map.emplace(residue, component_id);

            auto gaus_mean{
                plot_builder->CreateAtomGroupGausFunctionMean(group_key)
            };
            auto gaus_prior{ plot_builder->CreateAtomGroupGausFunctionPrior(group_key) };
            gaus_mean_map.emplace(residue, std::move(gaus_mean));
            gaus_prior_map.emplace(residue, std::move(gaus_prior));

            peeled_response_hist_map.emplace(residue,
                plot_builder->CreateDistanceToPeeledResponseHistogram(group_key, 10, 0.0, 2.0, 500, y_min, y_max));
        }

        std::unique_ptr<TH2> frame[col_size][row_size];
        std::unique_ptr<TPaveText> info_text[col_size][row_size];
        std::unique_ptr<TPaveText> result_text[col_size][row_size];
        for (int i = 0; i < col_size; i++)
        {
            for (int j = 0; j < row_size; j++)
            {
                auto par_id{ row_size - j - 1 };
                auto residue_id{ par_id * col_size + i };
                auto residue{ standard_residue_list.at(static_cast<size_t>(residue_id)) };

                root_helper::FindPadInCanvasPartition(canvas.get(), i, j);
                root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
                root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
                auto x_factor{ root_helper::GetPadXfactorInCanvasPartition(canvas.get(), gPad) };
                auto y_factor{ root_helper::GetPadYfactorInCanvasPartition(canvas.get(), gPad) };
                frame[i][j] = root_helper::CreateHist2D(Form("frame_%d_%d", i, j),"", 500, 0.01, 1.99, 500, y_min, y_max);
                root_helper::SetAxisLabelAttribute(frame[i][j]->GetXaxis(), 60.0f, 0.01f, 133);
                root_helper::SetAxisTickAttribute(frame[i][j]->GetXaxis(), static_cast<float>(y_factor*0.08/x_factor), 505);
                root_helper::SetAxisLabelAttribute(frame[i][j]->GetYaxis(), 60.0f, 0.01f, 133);
                root_helper::SetAxisTickAttribute(frame[i][j]->GetYaxis(), static_cast<float>(x_factor*0.05/y_factor), 505);
                root_helper::SetLineAttribute(frame[i][j].get(), 1, 0);
                frame[i][j]->GetXaxis()->SetTitle("");
                frame[i][j]->GetYaxis()->SetTitle("");
                frame[i][j]->SetStats(0);
                frame[i][j]->Draw("");

                if (!peeled_response_hist_map.contains(residue)) continue;
                auto & peeled_response_hist{ peeled_response_hist_map.at(residue) };
                peeled_response_hist->Draw("CANDLE3 SAME");
                root_helper::SetLineAttribute(peeled_response_hist.get(), 1, 1, kAzure-7, 0.5f);
                root_helper::SetFillAttribute(peeled_response_hist.get(), 1001, kAzure-7, 0.3f);

                info_text[i][j] = root_helper::CreatePaveText(0.65, 0.80, 0.99, 0.99, "nbNDC ARC", true);
                root_helper::SetPaveTextDefaultStyle(info_text[i][j].get());
                root_helper::SetPaveAttribute(info_text[i][j].get(), 0, 0.2);
                root_helper::SetLineAttribute(info_text[i][j].get(), 1, 0);
                root_helper::SetTextAttribute(info_text[i][j].get(), 50.0f, 103, 22);
                root_helper::SetFillAttribute(info_text[i][j].get(), 1001, kAzure-7, 0.5f);
                info_text[i][j]->AddText(component_id_map.at(residue).data());
                info_text[i][j]->Draw();

                auto & gaus_mean{ gaus_mean_map.at(residue) };
                auto & gaus_prior{ gaus_prior_map.at(residue) };
                if (gaus_mean)
                {
                    root_helper::SetLineAttribute(gaus_mean.get(), 3, 3, kBlue);
                    gaus_mean->Draw("SAME");
                }
                if (gaus_prior)
                {
                    root_helper::SetLineAttribute(gaus_prior.get(), 2, 3, kRed);
                    gaus_prior->Draw("SAME");
                }

                result_text[i][j] = root_helper::CreatePaveText(0.11, 0.10, 0.95, 0.20, "nbNDC", true);
                root_helper::SetPaveTextDefaultStyle(result_text[i][j].get());
                root_helper::SetLineAttribute(result_text[i][j].get(), 1, 0);
                root_helper::SetTextAttribute(result_text[i][j].get(), 25.0f, 133, 22, 0.0f, kRed);
                root_helper::SetFillAttribute(result_text[i][j].get(), 4000);
                if (gaus_prior) result_text[i][j]->AddText(
                    Form("A = %.2f,   #tau = %.2f,   C = %.2f",
                        gaus_prior->GetParameter(0), gaus_prior->GetParameter(1), gaus_prior->GetParameter(2))
                );
                result_text[i][j]->Draw();
            }
        }

        canvas->cd();
        auto pad_extra_0{ root_helper::CreatePad("pad_extra_0","", 0.00, 0.88, 1.00, 1.00) };
        pad_extra_0->Draw();
        pad_extra_0->cd();
        root_helper::SetPadDefaultStyle(pad_extra_0.get());
        root_helper::SetFillAttribute(pad_extra_0.get(), 4000);
        root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.01, 0.01);

        auto spot{ spot_list.at(k) };
        auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
        auto spot_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC ARC", false) };
        root_helper::SetPaveTextMarginInCanvas(gPad, spot_text.get(), 0.01, 0.91, 0.02, 0.01);
        root_helper::SetPaveTextDefaultStyle(spot_text.get());
        root_helper::SetFillAttribute(spot_text.get(), 1001, spot_color, 0.3f);
        root_helper::SetLineAttribute(spot_text.get(), 1, 3, spot_color);
        root_helper::SetTextAttribute(spot_text.get(), 90.0f, 133, 22);
        spot_text->AddText(painter_internal::GetMainChainSpotLabel(spot).data());
        spot_text->Draw();

        auto resolution_text{ CreateResolutionPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, resolution_text.get(), 0.10, 0.76, 0.02, 0.01);
        resolution_text->SetTextSize(90.0f);
        resolution_text->Draw();

        auto map_info_text{ CreateDataInfoPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, map_info_text.get(), 0.25, 0.53, 0.02, 0.01);
        map_info_text->SetTextSize(70.0f);
        map_info_text->Draw();

        auto legend{ root_helper::CreateLegend(0.50, 0.02, 1.00, 0.99, false) };
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetFillAttribute(legend.get(), 4000);
        root_helper::SetTextAttribute(legend.get(), 40.0f, 133, 12, 0.0);
        legend->SetMargin(0.15f);
        if (gaus_prior_map.contains(Residue::ALA) && gaus_prior_map.at(Residue::ALA)) legend->AddEntry(gaus_prior_map.at(Residue::ALA).get(),"Group prior", "l");
        if (gaus_mean_map.contains(Residue::ALA) && gaus_mean_map.at(Residue::ALA)) legend->AddEntry(gaus_mean_map.at(Residue::ALA).get(),"Group mean", "l");
        if (peeled_response_hist_map.contains(Residue::ALA) && peeled_response_hist_map.at(Residue::ALA)) legend->AddEntry(peeled_response_hist_map.at(Residue::ALA).get(),"Peeled responses", "l");
        legend->Draw();

        canvas->cd();
        auto pad_extra_1{ root_helper::CreatePad("pad_extra_1","", 0.00, 0.10, 0.05, 0.88) };
        pad_extra_1->Draw();
        pad_extra_1->cd();
        root_helper::SetPadDefaultStyle(pad_extra_1.get());
        root_helper::SetFillAttribute(pad_extra_1.get(), 4000);
        auto y_title_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC", false) };
        root_helper::SetPaveTextDefaultStyle(y_title_text.get());
        root_helper::SetFillAttribute(y_title_text.get(), 4000);
        root_helper::SetTextAttribute(y_title_text.get(), 70.0f, 133, 22);
        y_title_text->AddText("Peeled Response (normalized map)");
        auto y_text{ y_title_text->GetLineWith("normalized") };
        y_text->SetTextAngle(90.0f);
        y_title_text->Draw();

        canvas->cd();
        auto pad_extra_2{ root_helper::CreatePad("pad_extra_2","", 0.10, 0.00, 0.98, 0.05) };
        pad_extra_2->Draw();
        pad_extra_2->cd();
        root_helper::SetPadDefaultStyle(pad_extra_2.get());
        root_helper::SetFillAttribute(pad_extra_2.get(), 4000);
        auto x_title_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC", false) };
        root_helper::SetPaveTextDefaultStyle(x_title_text.get());
        root_helper::SetFillAttribute(x_title_text.get(), 4000);
        root_helper::SetTextAttribute(x_title_text.get(), 70.0f, 133, 22);
        x_title_text->AddText("Radial Distance #[]{#AA}");
        x_title_text->Draw();

        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }

    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
    #endif
}

namespace core {

void PaintGaus(const ModelObjectList & model_objects, const std::string & output_folder)
{
    GausPainter painter{ model_objects, output_folder };
    painter.Run();
}

} // namespace core

#ifdef HAVE_ROOT
void GausPainter::RemodelFrameInPad(
    TH2 * frame, TPad * pad, double x_tick, double y_tick)
{
    pad->cd();
    root_helper::SetPadLayout(pad, 1, 1, 0, 0, 0, 0);
    auto x_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, x_tick, 0) };
    auto y_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, y_tick, 1) };
    root_helper::SetAxisTickAttribute(frame->GetXaxis(), static_cast<float>(x_tick_length), 505);
    root_helper::SetAxisTickAttribute(frame->GetYaxis(), static_cast<float>(y_tick_length), 505);
    frame->SetStats(0);
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
}

std::unique_ptr<TPaveText> GausPainter::CreateDataInfoPaveText(
    ModelObject * model_object) const
{
    auto pavetext{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(pavetext.get());
    root_helper::SetPaveAttribute(pavetext.get(), 0, 0.1);
    root_helper::SetFillAttribute(pavetext.get(), 1001, kAzure-7, 0.5);
    root_helper::SetTextAttribute(pavetext.get(), 55, 133, 12);
    pavetext->AddText(("#font[102]{PDB-" + model_object->GetPdbID() +"}").data());
    pavetext->AddText(("#font[102]{"+ model_object->GetEmdID() +"}").data());
    return pavetext;
}

std::unique_ptr<TPaveText> GausPainter::CreateResolutionPaveText(
    ModelObject * model_object) const
{
    auto pavetext{ root_helper::CreatePaveText(0.00, 0.00, 1.00, 1.00, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(pavetext.get());
    root_helper::SetPaveAttribute(pavetext.get(), 0, 0.1);
    root_helper::SetFillAttribute(pavetext.get(), 1001, kAzure-7);
    root_helper::SetLineAttribute(pavetext.get(), 1, 0);
    root_helper::SetTextAttribute(pavetext.get(), 75.0f, 133, 22, 0.0, kYellow-10);
    if (model_object->GetEmdID().find("Simulation") != std::string::npos)
    {
        pavetext->AddText(Form("#sigma_{B}=%.2f", model_object->GetResolution()));
    }
    else
    {
        pavetext->AddText(Form("%.2f #AA", model_object->GetResolution()));
    }
    return pavetext;
}
#endif


} // namespace rhbm_gem

namespace rhbm_gem {

#ifdef HAVE_ROOT
namespace {

void DrawGroupReference(double x1, double y1, double x2, double y2)
{
    TLine line;
    root_helper::SetLineAttribute(&line, 2, 2, kGray+2);
    line.DrawLine(x1, y1, x2, y2);
}

void DrawGroupResidueSeries(TGraph & graph, bool signal)
{
    if (graph.GetN() == 0)
    {
        if (!signal) graph.Draw("PL X0");
        return;
    }

    bool has_gap{};
    for (int i = 1; i < graph.GetN(); ++i)
        has_gap |= graph.GetPointX(i) != graph.GetPointX(i - 1) + 1.0;
    if (!has_gap)
    {
        graph.Draw(signal ? "PL" : "PL X0");
        return;
    }

    TLine line;
    root_helper::SetLineAttribute(&line, graph.GetLineStyle(), graph.GetLineWidth(), graph.GetLineColor());
    for (int i = 1; i < graph.GetN(); ++i)
        if (graph.GetPointX(i) == graph.GetPointX(i - 1) + 1.0)
            line.DrawLine(graph.GetPointX(i - 1), graph.GetPointY(i - 1), graph.GetPointX(i), graph.GetPointY(i));
    graph.Draw(signal ? "P" : "P X0");
}

} // namespace

void GausPainter::PaintGroupGausAminoAcidMainChainComponent(
    ModelObject * model_object, const std::string & name,
    const painter_internal::MainChainGroupPlotData & groups)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "GausPainter::PaintGroupGausAminoAcidMainChainComponent");

    const auto view{ model_object->GetAnalysisView() };
    PotentialPlotBuilder plot_builder{ model_object };
    const auto & spot_list{ painter_internal::kMainChainGroupSpots };
    const auto & group_key_list_map{ groups.keys_by_spot };

    std::vector<std::string> component_id_list;
    for (const auto & [residue, x] : groups.residue_positions)
    {
        const auto * component{ model_object->FindChemicalComponentEntry(static_cast<ComponentKey>(residue)) };
        component_id_list.push_back(component ? component->GetComponentId() : ChemicalDataHelper::GetLabel(residue));
    }
    std::unique_ptr<TH1D> count_hist;
    const auto & ca_keys{ group_key_list_map.at(Spot::CA) };
    if (!ca_keys.empty())
    {
        const auto size{ static_cast<int>(component_id_list.size()) };
        count_hist = root_helper::CreateHist1D("hist_component", "Component Count", size, -0.5, size - 0.5);
        for (const auto key : ca_keys)
        {
            const auto x{ groups.residue_positions.at(data_internal::GetResidueFromGroupKey(key)) };
            count_hist->SetBinContent(x + 1, static_cast<double>(view.GetAtomObjectList(key).size()));
        }
    }

    gStyle->SetLineScalePS(2.0);
    gStyle->SetGridColor(kGray);
    gStyle->SetEndErrorSize(5.0f);

    auto canvas{ root_helper::CreateCanvas("test","", 1500, 750) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    using enum GroupPlotFeature;
    for (const auto feature : {Amplitude, RelativeMagnitude, RelativeWidth})
    {
        const bool signal{ feature != Amplitude };
        const char * residue_title{ "Amplitude" };
        const char * scatter_title{ GroupFeatureTitle(feature) };
        if (feature == RelativeMagnitude)
        {
            residue_title = "#splitline{Relative}{Magnitude}";
            scatter_title = "Relative Magnitude";
        }
        else if (feature == RelativeWidth)
            residue_title = "#splitline{Relative}{Width}";

        const int pad_size{ 8 };

        std::unique_ptr<TPad> pad[pad_size];
        std::unique_ptr<TH2> frame[pad_size];

        pad[0] = root_helper::CreatePad("pad0","", 0.55, 0.80, 1.00, 1.00); // The title pad
        pad[1] = root_helper::CreatePad("pad1","", 0.00, 0.00, 0.55, 0.45); // The bottom-left pad
        pad[2] = root_helper::CreatePad("pad2","", 0.00, 0.45, 0.55, 0.80); // The top-left pad
        pad[3] = root_helper::CreatePad("pad3","", 0.55, 0.00, 0.90, 0.60); // The bottom-middle pad
        pad[4] = root_helper::CreatePad("pad4","", 0.55, 0.60, 0.90, 0.80); // The top-middle pad
        pad[5] = root_helper::CreatePad("pad5","", 0.90, 0.00, 1.00, 0.60); // The bottom-right pad
        pad[6] = root_helper::CreatePad("pad6","", 0.90, 0.60, 1.00, 0.80); // The top-right pad
        pad[7] = root_helper::CreatePad("pad7","", 0.00, 0.80, 0.55, 1.00); // The left-title pad

        frame[0] = root_helper::CreateHist2D("hist_0","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[1] = root_helper::CreateHist2D("hist_1","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[2] = root_helper::CreateHist2D("hist_2","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[3] = root_helper::CreateHist2D("hist_3","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[4] = root_helper::CreateHist2D("hist_4","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[5] = root_helper::CreateHist2D("hist_5","", 100, 0.0, 1.0, 100, 0.0, 1.0);
        frame[6] = root_helper::CreateHist2D("hist_6","", 100, 0.0, 1.0, 100, 0.0, 1.0);

        std::map<Spot, std::unique_ptr<TGraph>> amplitude_graph_map;
        std::map<Spot, std::unique_ptr<TGraph>> width_graph_map;
        std::map<Spot, std::unique_ptr<TGraph>> correlation_graph_map;
        std::map<Spot, std::unique_ptr<TH2D>> amplitude_hist_map;
        std::map<Spot, std::unique_ptr<TH2D>> width_hist_map;
        std::vector<double> amplitude_array, width_array;

        for (const auto & [spot, group_key_list] : group_key_list_map)
        {
            std::unique_ptr<TGraph> amplitude_graph, width_graph, correlation_graph;
            if (signal)
            {
                amplitude_graph = std::make_unique<TGraph>();
                width_graph = std::make_unique<TGraph>();
                correlation_graph = std::make_unique<TGraph>();
                for (const auto & point : groups.points)
                {
                    if (point.spot != spot || !point.signal) continue;
                    const auto & [magnitude, relative_width, fraction] = *point.signal;
                    const auto x{ groups.residue_positions.at(point.residue) };
                    const auto value{ feature == RelativeWidth ? relative_width : magnitude };
                    amplitude_graph->AddPoint(x, value);
                    width_graph->AddPoint(x, fraction);
                    correlation_graph->AddPoint(fraction, value);
                }
            }
            else
            {
                amplitude_graph = plot_builder.CreateAtomGausEstimateToResidueGraph(group_key_list, 0);
                width_graph = plot_builder.CreateAtomGausEstimateToResidueGraph(group_key_list, 1);
                correlation_graph = plot_builder.CreateAtomGausEstimateScatterGraph(group_key_list, 1, 0);
                for (auto * graph : {amplitude_graph.get(), width_graph.get()})
                    for (int i = 0; i < graph->GetN(); ++i)
                    {
                        const auto residue{ static_cast<Residue>(static_cast<int>(graph->GetPointX(i)) + 1) };
                        graph->SetPointX(i, groups.residue_positions.at(residue));
                    }
            }
            for (int p = 0; p < amplitude_graph->GetN(); p++)
            {
                amplitude_array.push_back(amplitude_graph->GetPointY(p));
                width_array.push_back(width_graph->GetPointY(p));
            }
            const auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
            const auto spot_marker{ painter_internal::GetMainChainSpotOpenMarker(spot) };
            const auto spot_line{ painter_internal::GetMainChainSpotLineStyle(spot) };
            for (auto * graph : {amplitude_graph.get(), width_graph.get(), correlation_graph.get()})
            {
                root_helper::SetMarkerAttribute(graph, spot_marker, 1.5f, spot_color);
                root_helper::SetLineAttribute(graph, spot_line, 1, spot_color);
            }

            amplitude_graph_map[spot] = std::move(amplitude_graph);
            width_graph_map[spot] = std::move(width_graph);
            correlation_graph_map[spot] = std::move(correlation_graph);
        }

        if (signal)
        {
            amplitude_array.push_back(1.0);
            width_array.push_back(0.0);
        }
        auto scaling{ 0.3 };
        auto amplitude_range{ painter_internal::ComputePlotRange(amplitude_array, scaling) };
        auto width_range{ painter_internal::ComputePlotRange(width_array, scaling) };
        auto spot_count{ spot_list.size() };
        std::vector<std::string> spot_label_list;
        spot_label_list.reserve(spot_count);
        for (size_t i = 0; i < spot_count; i++)
        {
            auto spot{ spot_list.at(i) };
            auto spot_label{ painter_internal::GetMainChainSpotLabel(spot) };
            auto x_value{ static_cast<double>(i) };
            spot_label_list.emplace_back(spot_label);
            std::string name_amplitude{ "amplitude_hist_"+ spot_label };
            std::string name_width{ "width_hist_"+ spot_label };
            auto amplitude_hist{
                root_helper::CreateHist2D(
                    name_amplitude.data(),"",
                    static_cast<int>(spot_count), -0.5, static_cast<int>(spot_count)-0.5,
                    100, std::get<0>(amplitude_range), std::get<1>(amplitude_range))
            };
            auto width_hist{
                root_helper::CreateHist2D(
                    name_width.data(),"",
                    100, std::get<0>(width_range), std::get<1>(width_range),
                    static_cast<int>(spot_count), -0.5, static_cast<int>(spot_count)-0.5)
            };
            for (int p = 0; p < amplitude_graph_map.at(spot)->GetN(); p++)
            {
                amplitude_hist->Fill(x_value, amplitude_graph_map.at(spot)->GetPointY(p));
            }
            for (int p = 0; p < width_graph_map.at(spot)->GetN(); p++)
            {
                width_hist->Fill(width_graph_map.at(spot)->GetPointY(p), x_value);
            }
            auto spot_color{ painter_internal::GetMainChainSpotColor(spot) };
            root_helper::SetLineAttribute(amplitude_hist.get(), 1, 1, spot_color);
            root_helper::SetLineAttribute(width_hist.get(), 1, 1, spot_color);
            root_helper::SetFillAttribute(amplitude_hist.get(), 1001, spot_color, 0.3f);
            root_helper::SetFillAttribute(width_hist.get(), 1001, spot_color, 0.3f);
            amplitude_hist->SetBarWidth(0.6f);
            width_hist->SetBarWidth(0.6f);
            amplitude_hist_map[spot] = std::move(amplitude_hist);
            width_hist_map[spot] = std::move(width_hist);
        }

        canvas->cd();
        for (int i = 0; i < pad_size; i++)
        {
            root_helper::SetPadDefaultStyle(pad[i].get());
            pad[i]->Draw();
        }

        pad[0]->cd();
        auto info_text{ CreateDataInfoPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, info_text.get(), 0.04, 0.18, 0.02, 0.02);
        info_text->Draw();

        auto resolution_text{ CreateResolutionPaveText(model_object) };
        root_helper::SetPaveTextMarginInCanvas(gPad, resolution_text.get(), 0.28, 0.01, 0.02, 0.02);
        resolution_text->Draw();

        frame[0]->GetYaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));
        frame[1]->GetYaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[2]->GetYaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[3]->GetXaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));
        frame[4]->GetYaxis()->SetLimits(std::get<0>(amplitude_range), std::get<1>(amplitude_range));
        frame[4]->GetXaxis()->SetLimits(std::get<0>(width_range), std::get<1>(width_range));

        pad[1]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.11, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[0].get(), pad[1].get(), 0.0, 0.015);
        painter_internal::RemodelAxisLabels(frame[0]->GetXaxis(), component_id_list, 90.0, 12);
        root_helper::SetAxisTitleAttribute(frame[0]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[0]->GetYaxis(), signal ? 26.0f : 50.0f, signal ? 2.9f : 1.5f);
        root_helper::SetAxisLabelAttribute(frame[0]->GetXaxis(), 40.0f, 0.13f, 103, kCyan+3);
        root_helper::SetAxisLabelAttribute(frame[0]->GetYaxis(), 45.0f, 0.01f);
        frame[0]->GetYaxis()->SetTitle(signal ? "Charge Fraction" : "Width");
        frame[0]->Draw();
        if (signal)
            DrawGroupReference(frame[0]->GetXaxis()->GetXmin(), 0., frame[0]->GetXaxis()->GetXmax(), 0.);
        for (auto & [element, graph] : width_graph_map) DrawGroupResidueSeries(*graph, signal);

        pad[2]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.02, 0.01);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[1].get(), pad[2].get(), 0.0, 0.015);
        painter_internal::RemodelAxisLabels(frame[1]->GetXaxis(), component_id_list, 90.0, 12);
        root_helper::SetAxisTitleAttribute(frame[1]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[1]->GetYaxis(), signal ? 28.0f : 50.0f, signal ? 2.1f : 1.5f);
        root_helper::SetAxisLabelAttribute(frame[1]->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[1]->GetYaxis(), 45.0f, 0.01f);
        frame[1]->GetYaxis()->SetTitle(residue_title);
        frame[1]->Draw();
        if (signal)
            DrawGroupReference(frame[1]->GetXaxis()->GetXmin(), 1., frame[1]->GetXaxis()->GetXmax(), 1.);
        for (auto & [element, graph] : amplitude_graph_map) DrawGroupResidueSeries(*graph, signal);

        pad[3]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[4].get(), pad[3].get(), 0.03, 0.015);
        root_helper::SetAxisTitleAttribute(frame[4]->GetXaxis(), 40.0f, 1.1f);
        root_helper::SetAxisTitleAttribute(frame[4]->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame[4]->GetXaxis(), 40.0f, 0.01f);
        root_helper::SetAxisLabelAttribute(frame[4]->GetYaxis(), 40.0f, 0.01f);
        auto x_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.03, 0) };
        auto y_tick_length{ root_helper::ConvertGlobalTickLengthToPadTickLength(gPad, 0.015, 1) };
        root_helper::SetAxisTickAttribute(frame[4]->GetXaxis(), static_cast<float>(x_tick_length), 505);
        root_helper::SetAxisTickAttribute(frame[4]->GetYaxis(), static_cast<float>(y_tick_length), 505);
        frame[4]->GetYaxis()->SetTitle(scatter_title);
        frame[4]->GetXaxis()->SetTitle(signal ? "Charge Fraction" : GroupFeatureTitle(Width));
        frame[4]->Draw("");
        if (signal)
        {
            const auto [x_min, x_max]{ width_range };
            const auto [y_min, y_max]{ amplitude_range };
            DrawGroupReference(x_min, 1., x_max, 1.);
            DrawGroupReference(0., y_min, 0., y_max);
        }
        for (auto & [element, graph] : correlation_graph_map)
            if (!signal || graph->GetN() > 0) graph->Draw(signal ? "P" : "P X0");

        pad[4]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.02, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[3].get(), pad[4].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame[3]->GetYaxis(), spot_label_list, 0.0, 22);
        root_helper::SetAxisTitleAttribute(frame[3]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[3]->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame[3]->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[3]->GetYaxis(), 35.0f, 0.04f, 103);
        frame[3]->GetYaxis()->SetTitle("Element");
        frame[3]->Draw();
        for (auto & [element, hist] : width_hist_map) hist->Draw("CANDLEY3 SAME");

        pad[5]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.01, 0.01, 0.12, 0.02);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[2].get(), pad[5].get(), 0.0, 0.0);
        painter_internal::RemodelAxisLabels(frame[2]->GetXaxis(), spot_label_list, 0.0, -1);
        root_helper::SetAxisTitleAttribute(frame[2]->GetXaxis(), 40.0f, 1.0f);
        root_helper::SetAxisTitleAttribute(frame[2]->GetYaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[2]->GetXaxis(), 35.0f, 0.005f, 103);
        root_helper::SetAxisLabelAttribute(frame[2]->GetYaxis(), 0.0f);
        frame[2]->GetXaxis()->SetTitle("Element");
        frame[2]->Draw();
        for (auto & [element, hist] : amplitude_hist_map) hist->Draw("CANDLE3 SAME");

        pad[6]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.02, 0.02, 0.20, 0.20);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        auto legend{
            root_helper::CreateLegend(0.00, 0.00, 1.00, 1.00, false)
        };
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetTextAttribute(legend.get(), 28.0f, 103, 12);
        for (auto & spot : spot_list)
        {
            auto spot_label{ painter_internal::GetMainChainSpotLabel(spot) };
            legend->AddEntry(
                amplitude_graph_map.at(spot).get(), spot_label.data(), "lp");
        }
        legend->SetNColumns(1);
        legend->SetMargin(0.65f);
        legend->Draw();

        pad[7]->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.10, 0.00, 0.02, 0.01);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0);
        RemodelFrameInPad(frame[6].get(), pad[7].get(), 0.0, 0.015);
        painter_internal::RemodelAxisLabels(frame[6]->GetXaxis(), component_id_list, 90.0, 12);
        root_helper::SetAxisTitleAttribute(frame[6]->GetXaxis(), 0.0f);
        root_helper::SetAxisTitleAttribute(frame[6]->GetYaxis(), 40.0f, 1.2f);
        root_helper::SetAxisLabelAttribute(frame[6]->GetXaxis(), 0.0f);
        root_helper::SetAxisLabelAttribute(frame[6]->GetYaxis(), 0.0f);
        root_helper::SetAxisTickAttribute(frame[6]->GetYaxis(), 0.0f, 504);
        frame[6]->GetYaxis()->SetTitle("#splitline{Member}{Counts}");
        frame[6]->GetYaxis()->SetLimits(0.5, count_hist ? std::max(1.0, count_hist->GetMaximum()*1.1) : 1.0);
        frame[6]->GetYaxis()->CenterTitle();
        frame[6]->Draw();
        gStyle->SetTextFont(132);
        if (count_hist)
        {
            root_helper::SetFillAttribute(count_hist.get(), 1001, kAzure-7, 0.5f);
            root_helper::SetLineAttribute(count_hist.get(), 0, 0);
            root_helper::SetMarkerAttribute(count_hist.get(), 20, 7.0f, kAzure);
            count_hist->Draw("BAR TEXT0 SAME");
        }
        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }

    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
}
#endif

} // namespace rhbm_gem
