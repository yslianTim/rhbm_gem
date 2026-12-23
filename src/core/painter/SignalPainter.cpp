#include <rhbm_gem/core/PainterFunctions.hpp>

#include "detail/PainterModelValidation.hpp"
#include "detail/PainterStyle.hpp"
#include "detail/PotentialPlotBuilder.hpp"
#include "detail/SignalPlotData.hpp"

#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include <algorithm>

#ifdef HAVE_ROOT
#include "data/detail/AtomClassifier.hpp"

#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/ROOTHelper.hpp>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH2.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TStyle.h>

#include <iomanip>
#include <map>
#include <set>
#include <span>
#include <sstream>
#endif

namespace rhbm_gem {
namespace {

using painter_internal::SignalPlotPoint;

class SignalPainter
{
public:
    explicit SignalPainter(const std::string & output_folder) :
        m_folder_path{ path_helper::EnsureTrailingSlash(output_folder) }
    {
    }

    void Run(const core::ModelObjectList & models) const;

private:
    std::string m_folder_path;

#ifdef HAVE_ROOT
    void PaintAtomXYPosition(ModelObject * model_object, const std::string & name) const;
    void PaintAverageQScoreToSequenceSummary(ModelObject * model_object, const std::string & name) const;
#endif
};

#ifdef HAVE_ROOT

constexpr std::array kParameterTitles{
    "Amplitude #font[2]{A}", "Width #font[2]{#tau}", "Charge #font[2]{C}" };
constexpr std::array kSignalTitles{
    "Relative Integrated Magnitude", "Relative Width", "Signed Integrated Charge Fraction" };
constexpr std::array<std::pair<std::size_t, std::size_t>, 3> kScatterAxes{{ {0, 1}, {2, 0}, {2, 1} }};

using ScatterGraphs = std::map<Element, std::unique_ptr<TGraph>>;

enum class ScatterXRange { Data, Percentile };

struct ScatterPage
{
    const char * x_title;
    const char * y_title;
    const char * heading;
    ScatterXRange x_range{ ScatterXRange::Data };
    bool joint_parameter_style{};
    ScatterGraphs graphs{};
};

void DrawScatterPages(const std::string & file_path, std::span<const ScatterPage> pages)
{
    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);
    auto canvas{ root_helper::CreateCanvas("test", "", 1300, 1000) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);

    for (const auto & page : pages)
    {
        std::vector<double> x_values, y_values;
        for (const auto & [element, graph] : page.graphs)
        {
            for (int p = 0; p < graph->GetN(); ++p)
            {
                x_values.push_back(graph->GetPointX(p));
                y_values.push_back(graph->GetPointY(p));
            }
        }
        auto x_range{ painter_internal::ComputePlotRange(x_values, 0.2) };
        if (page.x_range == ScatterXRange::Percentile)
        {
            const auto percentile{ array_helper::ComputeScalingPercentileRangeTuple(x_values, 0.2, 0.1, 0.999) };
            const auto [low, high]{ percentile };
            if (std::isfinite(low) && std::isfinite(high) && high > low) x_range = percentile;
        }
        const auto [x_min, x_max]{ x_range };
        const auto [y_min, y_max]{ painter_internal::ComputePlotRange(y_values, 0.2) };

        canvas->cd();
        root_helper::SetPadMarginInCanvas(gPad, 0.12, 0.20, 0.12, 0.10);
        root_helper::SetPadLayout(gPad, 1, 1, 0, 0);
        auto frame{ root_helper::CreateHist2D("frame", "", 500, x_min, x_max, 500, y_min, y_max) };
        root_helper::SetAxisTitleAttribute(frame->GetXaxis(), 50.0f, 1.1f);
        root_helper::SetAxisTitleAttribute(frame->GetYaxis(), 50.0f, 1.4f);
        root_helper::SetAxisLabelAttribute(frame->GetXaxis(), 45.0f, 0.01f);
        root_helper::SetAxisLabelAttribute(frame->GetYaxis(), 45.0f, 0.01f);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle(page.x_title);
        frame->GetYaxis()->SetTitle(page.y_title);
        frame->GetXaxis()->CenterTitle();
        frame->GetYaxis()->CenterTitle();
        frame->Draw();

        auto legend{ root_helper::CreateLegend(0.81, 0.12, 0.98, 0.90, false) };
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetTextAttribute(legend.get(), 40.0f, 133, 12);
        root_helper::SetFillAttribute(legend.get(), 4000);
        for (const auto & [element, graph] : page.graphs)
        {
            const auto light{ ChemicalDataHelper::GetAtomicNumber(element) <= 8 };
            const auto color{ !page.joint_parameter_style || ChemicalDataHelper::IsStandardElement(element)
                ? ChemicalDataHelper::GetDisplayColor(element) : static_cast<short>(kRed) };
            root_helper::SetMarkerAttribute(graph.get(), ChemicalDataHelper::GetDisplayMarker(element),
                light ? 1.2f : 2.0f, color, light ? 0.2f : 1.0f);
            graph->Draw(page.joint_parameter_style ? "P X0" : "P");
            legend->AddEntry(graph.get(),
                Form("#font[102]{%s} (%d)", ChemicalDataHelper::GetLabel(element).c_str(), graph->GetN()), "p");
        }
        legend->Draw();

        auto heading{ root_helper::CreatePaveText(0.12, 0.91, 0.98, 0.99, "nbNDC ARC", false) };
        root_helper::SetPaveTextDefaultStyle(heading.get());
        root_helper::SetPaveAttribute(heading.get(), 0, 0.2);
        root_helper::SetLineAttribute(heading.get(), 1, 0);
        root_helper::SetFillAttribute(heading.get(), 1001, kAzure-7);
        root_helper::SetTextAttribute(heading.get(), 50.0f, 23, 22, 0.0, kYellow-10);
        heading->AddText(page.heading);
        heading->Draw();
        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }

    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
}

void PaintGausScatterPlot(ModelObject & model, const std::string & file_path)
{
    PotentialPlotBuilder builder{ &model };
    std::vector<ScatterPage> pages;
    for (std::size_t index = 0; index < kScatterAxes.size(); ++index)
    {
        const auto [x, y]{ kScatterAxes[index] };
        auto & page = pages.emplace_back(ScatterPage{kParameterTitles[x], kParameterTitles[y],
            "Atom-Based JCE Parameter Scatter Plot", ScatterXRange::Percentile, true});
        for (const auto & [element, name] : ChemicalDataHelper::GetElementLabelMap())
        {
            auto graph{ builder.CreateJointStageParameterScatterGraph(element, static_cast<int>(index)) };
            if (graph->GetN() > 0) page.graphs.emplace(element, std::move(graph));
        }
    }
    DrawScatterPages(file_path, pages);
}

void AddScatterPoint(ScatterGraphs & graphs, Element element, double x, double y)
{
    auto & graph{ graphs[element] };
    if (!graph) graph = std::make_unique<TGraph>();
    graph->SetPoint(graph->GetN(), x, y);
}

void PaintSignalScatterPlot(const std::vector<SignalPlotPoint> & signal_points,
    const std::vector<painter_internal::GeometryPlotPoint> & geometry_points, const std::string & file_path)
{
    std::vector<ScatterPage> pages;
    if (!signal_points.empty())
    {
        for (const auto & [x, y] : kScatterAxes)
        {
            auto & page = pages.emplace_back(ScatterPage{kSignalTitles[x], kSignalTitles[y],
                "JCE Signal Feature Scatter Plot"});
            for (const auto & point : signal_points)
                AddScatterPoint(page.graphs, point.atom->GetElement(), point.values[x], point.values[y]);
        }
    }
    if (!geometry_points.empty())
    {
        auto & page = pages.emplace_back(ScatterPage{"Normalized Neighbor Distance Sum",
            "Closest Neighbor Distance #[]{#AA}", "Local Geometry Feature Scatter Plot"});
        for (const auto & point : geometry_points)
            AddScatterPoint(page.graphs, point.atom->GetElement(), point.values[0], point.values[1]);
    }
    if (!pages.empty()) DrawScatterPages(file_path, pages);
}

void DrawMainChainSequence(const ModelObject & model, const std::vector<SignalPlotPoint> & points,
    const std::string & file_path, bool normalized)
{
    using ChainPoints = std::array<std::vector<const SignalPlotPoint *>, 4>;
    std::map<std::string, ChainPoints> chains;
    for (const auto & point : points)
    {
        const auto & atom{ *point.atom };
        std::size_t spot{};
        if (atom.GetSequenceID() >= 0 && data_internal::IsMainChainMember(atom.GetSpot(), spot) &&
            spot < ChainPoints{}.size() && atom.GetElement() == data_internal::GetMainChainElement(spot))
            chains[atom.GetChainID()][spot].push_back(&point);
    }
    if (chains.empty()) return;

    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);
    auto canvas{ root_helper::CreateCanvas("test", "", 1500, 1200) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::SetCanvasPartition(canvas.get(), 1, 3, 0.12f, 0.02f, 0.09f, 0.08f, 0.02f);
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    constexpr std::array signal_sequence_titles{
        "#splitline{Relative Integrated}{Magnitude}", "Relative Width",
        "#splitline{Signed Integrated}{Charge Fraction}" };
    const auto & titles{ normalized ? signal_sequence_titles : kParameterTitles };

    for (auto & [chain, by_spot] : chains)
    {
        std::vector<double> sequences;
        for (auto & series : by_spot)
        {
            std::stable_sort(series.begin(), series.end(), [](const auto * first, const auto * second) {
                return first->atom->GetSequenceID() < second->atom->GetSequenceID();
            });
            for (const auto * point : series) sequences.push_back(point->atom->GetSequenceID());
        }
        const auto [x_min, x_max]{ painter_internal::ComputePlotRange(sequences, 0.05) };
        std::array<std::unique_ptr<TH2D>, 3> frames;
        std::array<std::unique_ptr<TLine>, 3> references;
        std::array<std::array<std::unique_ptr<TGraph>, 4>, 3> graphs;
        std::unique_ptr<TLegend> legend;
        std::unique_ptr<TPaveText> heading;

        for (std::size_t row = 0; row < graphs.size(); ++row)
        {
            root_helper::FindPadInCanvasPartition(canvas.get(), 0, 2 - static_cast<int>(row));
            root_helper::SetPadLayout(gPad, 1, 1, 0, 0);
            std::vector<double> values;
            const double reference{ row == 2 ? 0.0 : 1.0 };
            if (normalized) values.push_back(reference);
            for (std::size_t spot = 0; spot < by_spot.size(); ++spot)
            {
                if (by_spot[spot].empty()) continue;
                auto & graph{ graphs[row][spot] };
                graph = std::make_unique<TGraph>();
                for (const auto * point : by_spot[spot])
                {
                    graph->SetPoint(graph->GetN(), point->atom->GetSequenceID(), point->values[row]);
                    values.push_back(point->values[row]);
                }
                const auto position{ data_internal::GetMainChainSpot(spot) };
                const auto color{ painter_internal::GetMainChainSpotColor(position) };
                root_helper::SetMarkerAttribute(graph.get(), painter_internal::GetMainChainSpotOpenMarker(position), 0.7f, color);
                root_helper::SetLineAttribute(graph.get(), 1, 1, color);
            }

            const auto [y_min, y_max]{ painter_internal::ComputePlotRange(values, 0.2) };
            auto & frame{ frames[row] };
            frame = root_helper::CreateHist2D(Form("sequence_frame_%zu", row), "", 100, x_min, x_max, 100, y_min, y_max);
            frame->SetStats(0);
            frame->GetYaxis()->SetTitle(titles[row]);
            frame->GetYaxis()->CenterTitle();
            root_helper::SetAxisTitleAttribute(frame->GetYaxis(), 30.0f, 1.5f, 133);
            root_helper::SetAxisLabelAttribute(frame->GetYaxis(), 29.0f, 0.005f, 133);
            root_helper::SetAxisTickAttribute(frame->GetYaxis(), 0.02f, 504);
            root_helper::SetAxisTickAttribute(frame->GetXaxis(), 0.03f, 510);
            if (row == 2)
            {
                frame->GetXaxis()->SetTitle(Form("Residue ID #[]{Chain %s}", chain.c_str()));
                frame->GetXaxis()->CenterTitle();
                root_helper::SetAxisTitleAttribute(frame->GetXaxis(), 38.0f, 1.0f, 133);
                root_helper::SetAxisLabelAttribute(frame->GetXaxis(), 32.0f, 0.01f, 133);
            }
            else frame->GetXaxis()->SetLabelSize(0);
            frame->Draw();

            if (normalized)
            {
                references[row] = root_helper::CreateLine(x_min, reference, x_max, reference);
                root_helper::SetLineAttribute(references[row].get(), 2, 2, kGray+2);
                references[row]->Draw();
            }
            for (const auto & graph : graphs[row])
                if (graph) graph->Draw("PL");

            if (row == 0)
            {
                heading = root_helper::CreatePaveText(0.12, 0.79, 0.65, 0.98, "nbNDC ARC", false);
                root_helper::SetPaveTextDefaultStyle(heading.get());
                root_helper::SetFillAttribute(heading.get(), 1001, kAzure-7);
                root_helper::SetTextAttribute(heading.get(), 36.0f, 133, 22, 0.0, kYellow-10);
                heading->AddText(Form("PDB-%s   %s   %.2f #AA", model.GetPdbID().c_str(),
                    model.GetEmdID().c_str(), model.GetResolution()));
                heading->Draw();
                legend = root_helper::CreateLegend(0.66, 0.79, 0.98, 0.98, false);
                root_helper::SetLegendDefaultStyle(legend.get());
                root_helper::SetFillAttribute(legend.get(), 4000);
                root_helper::SetTextAttribute(legend.get(), 33.0f, 133, 12);
                legend->SetNColumns(4);
                legend->SetColumnSeparation(0.12f);
                for (std::size_t spot = 0; spot < graphs[row].size(); ++spot)
                    if (const auto & graph{ graphs[row][spot] })
                        legend->AddEntry(graph.get(), painter_internal::GetMainChainElementLabel(spot).c_str(), "pl");
                legend->Draw();
            }
        }
        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
}

void PaintLocalGausToSequenceAminoAcidMainChain(const ModelObject & model, const std::string & file_path)
{
    DrawMainChainSequence(model, painter_internal::CollectJointParameterPlotPoints(model), file_path, false);
}

void PaintLocalSignalToSequenceAminoAcidMainChain(const ModelObject & model,
    const std::vector<SignalPlotPoint> & points, const std::string & file_path)
{
    DrawMainChainSequence(model, points, file_path, true);
}

void SignalPainter::PaintAtomXYPosition(
    ModelObject * model_object, const std::string & name) const
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "SignalPainter::PaintAtomXYPosition");
    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };

    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);

    auto canvas{ root_helper::CreateCanvas("test","", 1000, 1000) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);

    auto normalized_z_position{ 0.5 };
    auto z_ratio_window{ 0.1 };
    auto graph{ plot_builder->CreateAtomXYPositionTomographyGraph(
        normalized_z_position, z_ratio_window, true, true)
    };
    auto z_position{ model_object->GetModelPosition(2, normalized_z_position) };
    auto z_window{ model_object->GetModelLength(2) * z_ratio_window };
    auto com_pos{ model_object->GetCenterOfMassPosition() };
    std::vector<double> x_array, y_array;
    x_array.reserve(static_cast<size_t>(graph->GetN()));
    y_array.reserve(static_cast<size_t>(graph->GetN()));
    for (int p = 0; p < graph->GetN(); p++)
    {
        x_array.emplace_back(graph->GetPointX(p));
        y_array.emplace_back(graph->GetPointY(p));
    }

    auto x_range{ painter_internal::ComputePlotRange(x_array, 0.1) };
    double x_min{ std::get<0>(x_range) };
    double x_max{ std::get<1>(x_range) };

    auto y_range{ painter_internal::ComputePlotRange(y_array, 0.1) };
    double y_min{ std::get<0>(y_range) };
    double y_max{ std::get<1>(y_range) };

    canvas->cd();
    root_helper::SetPadMarginInCanvas(gPad, 0.15, 0.05, 0.12, 0.12);
    root_helper::SetPadLayout(gPad, 1, 1, 0, 0);

    auto frame{ root_helper::CreateHist2D("frame","", 500, x_min, x_max, 500, y_min, y_max) };
    root_helper::SetAxisTitleAttribute(frame->GetXaxis(), 50.0f, 1.1f);
    root_helper::SetAxisTitleAttribute(frame->GetYaxis(), 50.0f, 1.4f);
    root_helper::SetAxisLabelAttribute(frame->GetXaxis(), 45.0f, 0.01f);
    root_helper::SetAxisLabelAttribute(frame->GetYaxis(), 45.0f, 0.01f);
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle("Atom Position #font[2]{x} #[]{#AA}");
    frame->GetYaxis()->SetTitle("Atom Position #font[2]{y} #[]{#AA}");
    frame->Draw();
    root_helper::SetMarkerAttribute(graph.get(), 6, 1.0f, kAzure-7);
    graph->Draw("P X0");

    auto pos_text{ root_helper::CreatePaveText(0.0, 0.0, 1.0, 1.0, "nbNDC", false) };
    root_helper::SetPaveTextMarginInCanvas(gPad, pos_text.get(), 0.45, 0.06, 0.83, 0.12);
    root_helper::SetPaveTextDefaultStyle(pos_text.get());
    root_helper::SetFillAttribute(pos_text.get(), 4000);
    root_helper::SetTextAttribute(pos_text.get(), 35, 133, 32);
    pos_text->AddText(
        Form("Atom Position #font[2]{z} = %.1f #pm %.1f #[]{#AA}",
        z_position - com_pos.at(2), z_window*0.5));
    pos_text->Draw();

    auto title_text{ root_helper::CreatePaveText(0.02, 0.89, 0.67, 0.98, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(title_text.get());
    root_helper::SetPaveAttribute(title_text.get(), 0, 0.2);
    root_helper::SetLineAttribute(title_text.get(), 1, 0);
    root_helper::SetFillAttribute(title_text.get(), 1001, kAzure-7);
    root_helper::SetTextAttribute(title_text.get(), 47, 23, 22, 0.0, kYellow-10);
    title_text->AddText("Tomography of Atomic Model");
    title_text->Draw();

    auto model_text{ root_helper::CreatePaveText(0.69, 0.89, 0.95, 0.98, "nbNDC ARC", false) };
    root_helper::SetPaveTextDefaultStyle(model_text.get());
    root_helper::SetPaveAttribute(model_text.get(), 0, 0.2);
    root_helper::SetFillAttribute(model_text.get(), 1001, kAzure-7, 0.5f);
    root_helper::SetTextAttribute(model_text.get(), 50, 103, 22);
    model_text->AddText(Form("PDB-%s", model_object->GetPdbID().data()));
    model_text->Draw();

    root_helper::PrintCanvasPad(canvas.get(), file_path);
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);
}

void SignalPainter::PaintAverageQScoreToSequenceSummary(
    ModelObject * model_object,
    const std::string & name) const
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "SignalPainter::PaintAverageQScoreToSequenceSummary");

    auto plot_builder{ std::make_unique<PotentialPlotBuilder>(model_object) };

    gStyle->SetLineScalePS(1.5);
    gStyle->SetGridColor(kGray);
    auto canvas{ root_helper::CreateCanvas("test","", 1500, 600) };
    root_helper::SetCanvasDefaultStyle(canvas.get());

    const int method_count{ 3 };
    std::unique_ptr<TH2> frame;
    std::unordered_map<std::string, std::unique_ptr<TGraphErrors>> qscore_graph_map[method_count];
    qscore_graph_map[0] = plot_builder->CreateAverageQScoreToSequenceIDGraphMap(QScoreMode::Standard);
    qscore_graph_map[1] = plot_builder->CreateAverageQScoreToSequenceIDGraphMap(QScoreMode::JointPeeledStandard);
    qscore_graph_map[2] = plot_builder->CreateAverageQScoreToSequenceIDGraphMap(QScoreMode::JointPeeledModel);

    std::set<std::string> chains;
    for (const auto & graphs:qscore_graph_map)
        for (const auto & [chain,graph]:graphs) { (void)graph; chains.insert(chain); }
    if (chains.empty())
    {
        Logger::Log(LogLevel::Warning, "Skipping QScore plots. No residue scores available. "
            "Run qscore and supply --qscore-database with matching residue annotations.");
        return;
    }
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    for (const auto & chain_id:chains)
    {
        std::vector<double> x_array, y_array;
        for (const auto & graphs:qscore_graph_map)
        {
            const auto found=graphs.find(chain_id);
            if (found==graphs.end()) continue;
            for (int p=0;p<found->second->GetN();++p)
            {
                x_array.push_back(found->second->GetPointX(p));
                y_array.push_back(found->second->GetPointY(p));
            }
        }
        const auto [y_min,y_max]=QScoreDisplayRange(y_array);
        auto x_range{ painter_internal::ComputePlotRange(x_array, 0.05) };
        auto x_min{ std::get<0>(x_range) };
        auto x_max{ std::get<1>(x_range) };

        std::unique_ptr<TLegend> legend;
        root_helper::SetPadLayout(gPad, 1, 1, 0, 0, 0, 0);
        root_helper::SetPadFrameAttribute(gPad, 0, 0, 4000, 0, 0, 0, 0);
        root_helper::SetPadMarginInCanvas(gPad, 0.09, 0.01, 0.16, 0.20);
        if (frame == nullptr)
        {
            frame = root_helper::CreateHist2D("frame","", 500, 0.0, 1.0, 500, 0.0, 1.0);
            root_helper::SetAxisTitleAttribute(frame->GetXaxis(), 45.0f, 0.9f, 133);
            root_helper::SetAxisLabelAttribute(frame->GetXaxis(), 40.0f, 0.01f, 133);
            root_helper::SetAxisTickAttribute(frame->GetXaxis(), static_cast<float>(0.05), 510);
            root_helper::SetAxisTitleAttribute(frame->GetYaxis(), 45.0f, 1.3f, 133);
            root_helper::SetAxisLabelAttribute(frame->GetYaxis(), 40.0f, 0.005f, 133);
            root_helper::SetAxisTickAttribute(frame->GetYaxis(), static_cast<float>(0.02), 506);
            frame->GetXaxis()->CenterTitle();
            frame->GetYaxis()->CenterTitle();
            frame->SetStats(0);
        }
        frame->GetXaxis()->SetTitle(Form("Residue ID #[]{Chain %s}", chain_id.data()));
        frame->GetYaxis()->SetTitle("Q-Score");
        frame->GetXaxis()->SetLimits(x_min, x_max);
        frame->GetYaxis()->SetLimits(y_min, y_max);
        frame->Draw();

        short marker_list[method_count] = { 20, 24, 25 };
        short color_list[method_count] = { kBlue, kGreen+1, kRed };
        for (size_t k = 0; k < method_count; k++)
        {
            const auto found=qscore_graph_map[k].find(chain_id);
            if (found==qscore_graph_map[k].end()) continue;
            root_helper::SetMarkerAttribute(
                found->second.get(),
                marker_list[k], 1.2f, color_list[k]);
            root_helper::SetLineAttribute(
                found->second.get(),
                1, 1, color_list[k]);
            found->second->Draw("PL X0");
        }

        legend = root_helper::CreateLegend(0.10, 0.81, 0.99, 0.99, false);
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetFillAttribute(legend.get(), 4000);
        root_helper::SetTextAttribute(legend.get(), 25.0f, 133, 12, 0.0);
        legend->SetMargin(0.15f);
        legend->SetNColumns(1);
        for (std::size_t k=0;k<method_count;++k)
        {
            const auto found=qscore_graph_map[k].find(chain_id);
            if (found!=qscore_graph_map[k].end())
                legend->AddEntry(found->second.get(),QScoreMethodLabels[k],"lp");
            else legend->AddEntry(static_cast<TObject *>(nullptr),QScoreMethodLabels[k],"");
        }
        legend->Draw();
        root_helper::PrintCanvasPad(canvas.get(), file_path);
    }
    root_helper::PrintCanvasClose(canvas.get(), file_path);
    Logger::Log(LogLevel::Info, " Output file: " + file_path);

    if (!std::isfinite(model_object->GetStandardAverageQScore())) return;
    const auto & atoms{ model_object->GetAtomList() };
    const bool selected_average{ std::any_of(atoms.begin(), atoms.end(), [](const auto & atom)
    {
        return atom->GetElement() != Element::HYDROGEN && std::isnan(atom->GetStandardQScore());
    }) };
    std::ostringstream average_qscore_message;
    average_qscore_message << (selected_average ? "Average Q-Score (selected atoms): " : "Average Q-Score: ")
                           << std::fixed << std::setprecision(3)
                           << model_object->GetStandardAverageQScore();
    Logger::Log(LogLevel::Info, average_qscore_message.str());
}

#endif

} // namespace

void SignalPainter::Run(const core::ModelObjectList & models) const
{
    for (const auto * model : models)
    {
        if (model->GetSelectedAtoms().empty())
            throw std::runtime_error("SignalPainter requires at least one selected atom.");
        if (!model->GetAnalysisView().GetJointResult() &&
            std::ranges::none_of(model->GetSelectedAtoms(), [](const auto * atom) {
                return painter_internal::GetJointOutputEstimate(*atom) != nullptr;
            }))
            throw std::runtime_error("SignalPainter requires Joint analysis data.");
    }

#ifdef HAVE_ROOT
    std::set<std::string> labels;
    for (auto * model : models)
    {
        auto label = model->GetPdbID().empty() ? path_helper::EnsureSanitizedTag(model->GetKeyTag()) + ".pdf" :
            painter_internal::BuildPainterOutputLabel(*model);
        // Multiple Joint runs can share the same PDB and simulation identifiers.
        if (!labels.insert(label).second)
        {
            label = path_helper::EnsureSanitizedTag(model->GetKeyTag()) + "_" + label;
            while (!labels.insert(label).second) label = "_" + label;
        }
        PaintAtomXYPosition(model, "atom_position_" + label);
        PaintGausScatterPlot(*model, m_folder_path + "gaus_scatter_" + label);
        PaintAverageQScoreToSequenceSummary(model, "average_qscore_to_sequence_summary_" + label);
        PaintLocalGausToSequenceAminoAcidMainChain(*model,
            m_folder_path + "local_gaus_to_sequence_amino_acid_main_chain_" + label);

        const auto points{ painter_internal::CollectNormalizedSignalPlotPoints(*model) };
        if (!points.empty())
            PaintLocalSignalToSequenceAminoAcidMainChain(*model, points,
                m_folder_path + "local_signal_to_sequence_amino_acid_main_chain_" + label);
        const auto geometry{ painter_internal::CollectGeometryPlotPoints(*model) };
        PaintSignalScatterPlot(points, geometry, m_folder_path + "signal_scatter_" + label);
    }
#endif
}

namespace core {

void PaintSignal(const ModelObjectList & model_objects, const std::string & output_folder)
{
    SignalPainter{output_folder}.Run(model_objects);
}

} // namespace core
} // namespace rhbm_gem
