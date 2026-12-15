#include <rhbm_gem/core/PainterFunctions.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#ifdef HAVE_ROOT
#include "detail/CollectivePlotData.hpp"
#include "detail/PainterModelValidation.hpp"
#include "detail/PainterStyle.hpp"

#include <rhbm_gem/utils/domain/ChemicalDataHelper.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/ROOTHelper.hpp>

#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <THLimitsFinder.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>

namespace rhbm_gem {
namespace {

using namespace painter_internal;

constexpr std::array kRows{"Relative Magnitude", "Relative Width", "Charge Fraction"};
constexpr std::array kBaselines{1., 1., 0.};
constexpr auto kColumns = kMainChainGroupSpots.size();
using GraphGrid = std::array<std::array<TGraphErrors, kColumns>, kRows.size()>;

struct ComparisonLayout
{
    int width, height;
    float bottom_margin, top_margin;
    double title_y, legend_bottom, legend_top, notice_y, spot_y, x_title_y;
};

// Use the frame geometry of GausPainter::PaintGroupSamplingAndPeelingComparison.
constexpr ComparisonLayout kSignalLayout{
    .width = 2000, .height = 1500, .bottom_margin = .10f, .top_margin = .12f,
    .title_y = .968, .legend_bottom = .922, .legend_top = 1. - 82. / 1500.,
    .notice_y = .93, .spot_y = .88 + 22. / 1500., .x_title_y = .025};

// Use the frame geometry of GausPainter::PaintPeeledResponseMainChain.
constexpr ComparisonLayout kWidthLayout{
    .width = 1000, .height = 350, .bottom_margin = .20f, .top_margin = .20f,
    .title_y = .96, .legend_bottom = .865, .legend_top = .925,
    .notice_y = .895, .spot_y = .83, .x_title_y = .065};

void SetPartitionLabels(TAxis * axis, double low, double high, float size, double inset)
{
    root_helper::SetAxisLabelAttribute(axis, size, .01f, 133);
    if (size == 0.f) return;

    // Interior pads have no margins. Omit labels that would straddle a frame edge.
    double first, last, step;
    int divisions;
    THLimitsFinder::Optimize(low, high, axis->GetNdivisions() % 100, first, last, divisions, step);
    const double clearance = inset * (high - low);
    if (first - low < clearance) axis->ChangeLabel(1, -1., 0.);
    if (high - last < clearance) axis->ChangeLabel(-1, -1., 0.);
}

void StyleGraph(TGraphErrors & graph, std::size_t series, float marker_size)
{
    constexpr std::array<short, 6> colors{kBlue + 1, kOrange + 7, kGreen + 2, kViolet, kPink + 7, kCyan + 2};
    const auto style = kMainChainGroupSpots[series % kColumns];
    const short color = series == 0 ? kBlack : colors[(series - 1) % colors.size()];
    root_helper::SetMarkerAttribute(&graph, series == 0 ? GetMainChainSpotSolidMarker(style) :
        GetMainChainSpotOpenMarker(style), marker_size, color);
    root_helper::SetLineAttribute(&graph, GetMainChainSpotLineStyle(style), 1, color);
}

class CollectivePainter
{
public:
    CollectivePainter(const core::ModelObjectList & models, const core::ReferenceModelGroupMap & references,
        const std::string & folder) :
        m_series{PrepareCollectivePlotData(models, references)}, m_folder{path_helper::EnsureTrailingSlash(folder)}
    {
    }

    void Run() const
    {
        PaintCollectiveGroupSignalToFscComparison("collective_group_signal_to_fsc_comparison.pdf");
        PaintCollectiveGroupSignalToWidthComparison("collective_group_signal_to_width_comparison.pdf");
        PaintCollectiveWidthToFscCorrelation("collective_width_to_fsc_correlation.pdf");
    }

private:
    std::vector<CollectiveSeries> m_series;
    std::string m_folder;

    void PaintCollectiveGroupSignalToFscComparison(const std::string & name) const
    {
        DrawCollectiveComparison(CollectivePlot::SignalToFsc, m_folder + name);
    }

    void PaintCollectiveGroupSignalToWidthComparison(const std::string & name) const
    {
        DrawCollectiveComparison(CollectivePlot::SignalToWidth, m_folder + name);
    }

    void PaintCollectiveWidthToFscCorrelation(const std::string & name) const
    {
        const auto line_scale = gStyle->GetLineScalePS();
        const auto grid_color = gStyle->GetGridColor();
        gStyle->SetLineScalePS(1.5);
        gStyle->SetGridColor(kGray);
        DrawCollectiveComparison(CollectivePlot::WidthToFsc, m_folder + name);
        gStyle->SetGridColor(grid_color);
        gStyle->SetLineScalePS(line_scale);
    }

    void DrawCollectiveComparison(CollectivePlot plot, const std::string & path) const;
};

void CollectivePainter::DrawCollectiveComparison(CollectivePlot plot, const std::string & path) const
{
    const bool fsc = plot != CollectivePlot::SignalToWidth;
    const bool width_to_fsc = plot == CollectivePlot::WidthToFsc;
    const auto rows = width_to_fsc ? 1u : kRows.size();
    std::vector<GraphGrid> graphs(m_series.size());
    std::vector<double> x_limits;
    std::array<std::vector<double>, kRows.size()> y_limits;
    std::vector<std::size_t> visible;
    bool all_0143 = true;
    for (std::size_t s = 0; s < m_series.size(); ++s)
    {
        const auto before = x_limits.size();
        for (std::size_t row = 0; row < rows; ++row)
        {
            for (std::size_t col = 0; col < kColumns; ++col)
            {
                auto & graph = graphs[s][row][col];
                StyleGraph(graph, s, width_to_fsc ? 1.f : 1.7f);
                for (const auto & model : m_series[s].models)
                {
                    const auto point = GetCollectiveGraphPoint(model, col, row, plot);
                    if (!point) continue;
                    const auto [x, y, ex, ey] = *point;
                    const int index = graph.GetN();
                    graph.SetPoint(index, x, y);
                    graph.SetPointError(index, ex, ey);
                    x_limits.insert(x_limits.end(), {x - ex, x + ex});
                    y_limits[row].insert(y_limits[row].end(), {y - ey, y + ey});
                    all_0143 = all_0143 && model.fsc_0143;
                }
            }
        }
        if (x_limits.size() != before) visible.push_back(s);
    }

    const auto [xmin, xmax] = ComputePlotRange(x_limits, .08, fsc ? .1 : .01);
    const auto x_title = !fsc ? "Group Width (#AA)" :
        all_0143 && !visible.empty() ? "FSC 0.143 Resolution (#AA)" : "FSC Resolution (#AA)";
    const auto legend_rows = std::max(1, static_cast<int>((visible.size() + 3) / 4));
    const auto & layout = width_to_fsc ? kWidthLayout : kSignalLayout;
    const float scale = static_cast<float>(layout.width) / kSignalLayout.width;
    auto canvas = root_helper::CreateCanvas("collective", "", layout.width, layout.height);
    root_helper::SetCanvasDefaultStyle(canvas.get());
    TLatex text;
    root_helper::SetTextAttribute(&text, 38.f * scale, 63, 12);
    text.DrawLatexNDC(.035, layout.title_y, width_to_fsc ? "Group Width vs. FSC Resolution" :
        fsc ? "Group Signal Features vs. FSC Resolution" : "Group Signal Features vs. Group Width");
    root_helper::SetTextAttribute(&text, 26.f * scale, 43, 32);
    text.DrawLatexNDC(.965, layout.title_y, "Mean #pm SD across available amino acid groups");

    const auto columns = static_cast<int>(std::min<std::size_t>(visible.size(), 4));
    auto legend = root_helper::CreateLegend(.03, layout.legend_bottom, .03 + .235 * columns, layout.legend_top);
    if (visible.empty())
    {
        root_helper::SetTextAttribute(&text, 26.f * scale, 43, 12);
        text.DrawLatexNDC(.035, layout.notice_y, fsc ?
            "No eligible groups with a valid FSC resolution" : "No spots with at least two valid amino acid groups");
    }
    else
    {
        root_helper::SetLegendDefaultStyle(legend.get());
        root_helper::SetTextAttribute(legend.get(), 26.f * scale / static_cast<float>(legend_rows), 43);
        legend->SetNColumns(columns);
        legend->SetMargin(.16f);
        for (const auto s : visible) legend->AddEntry(&graphs[s][0][0], m_series[s].name.c_str(), "pe");
        legend->Draw();
    }

    root_helper::SetCanvasPartition(canvas.get(), kColumns, static_cast<int>(rows), .10f, .02f,
        layout.bottom_margin, layout.top_margin, .01f, .01f);
    canvas->cd();
    root_helper::SetTextAttribute(&text, 70.f * scale, 133, 22);
    text.DrawLatexNDC(.54, layout.x_title_y, x_title);

    TLine line;
    root_helper::SetLineAttribute(&line, 2, 1, kGray + 1);
    for (std::size_t row = 0; row < rows; ++row)
    {
        if (!width_to_fsc) y_limits[row].push_back(kBaselines[row]);
        const auto [ymin, ymax] = ComputePlotRange(y_limits[row], .1, .01);
        for (std::size_t col = 0; col < kColumns; ++col)
        {
            root_helper::FindPadInCanvasPartition(canvas.get(), static_cast<int>(col),
                static_cast<int>(rows - row - 1));
            auto * pad = gPad;
            if (width_to_fsc)
            {
                root_helper::SetPadLayout(pad, 1, 1, 0, 0, 0, 0);
                root_helper::SetPadFrameAttribute(pad, 0, 0, 4000, 0, 0, 0);
            }
            auto * frame = pad->DrawFrame(xmin, ymin, xmax, ymax);
            const auto xf = root_helper::GetPadXfactorInCanvasPartition(canvas.get(), pad);
            const auto yf = root_helper::GetPadYfactorInCanvasPartition(canvas.get(), pad);
            root_helper::SetAxisTickAttribute(frame->GetXaxis(),
                visible.empty() ? 0.f : yf * (width_to_fsc ? .05f : .08f) / xf, 505);
            root_helper::SetAxisTickAttribute(frame->GetYaxis(), visible.empty() ? 0.f : xf * .05f / yf,
                width_to_fsc ? 506 : 505);
            const float x_label_size = width_to_fsc ? 25.f : 44.f;
            SetPartitionLabels(frame->GetXaxis(), xmin, xmax,
                !visible.empty() && row + 1 == rows ? x_label_size : 0.f, .10);
            SetPartitionLabels(frame->GetYaxis(), ymin, ymax, !visible.empty() && col == 0 ? 40.f * scale : 0.f, .045);
            if (col == 0)
            {
                const auto y = pad->GetAbsYlowNDC() + pad->GetAbsHNDC() * root_helper::GetYtoPadInCanvasPartition(.5);
                canvas->cd();
                root_helper::SetTextAttribute(&text, width_to_fsc ? 30.f : 43.f, 133, 22, 90.f);
                text.DrawLatexNDC(.025, y, width_to_fsc ? "Group Width (#AA)" : kRows[row]);
                pad->cd();
            }
            if (row == 0)
            {
                const auto x = pad->GetAbsXlowNDC() + pad->GetAbsWNDC() * root_helper::GetXtoPadInCanvasPartition(.5);
                root_helper::SetTextAttribute(&text, 32.f * scale, 63, 22);
                canvas->cd();
                text.DrawLatexNDC(x, layout.spot_y, ChemicalDataHelper::GetLabel(kMainChainGroupSpots[col]).c_str());
                pad->cd();
            }
            if (!width_to_fsc) line.DrawLine(xmin, kBaselines[row], xmax, kBaselines[row]);
            for (const auto s : visible)
            {
                auto & graph = graphs[s][row][col];
                if (graph.GetN()) graph.Draw("P");
            }
        }
    }
    root_helper::PrintCanvasPad(canvas.get(), path);
    Logger::Log(LogLevel::Info, " Output file: " + path);
}

} // namespace
} // namespace rhbm_gem
#endif

namespace rhbm_gem::core {

void PaintCollective(const ModelObjectList & model_objects,
    const ReferenceModelGroupMap & reference_model_groups, const std::string & output_folder)
{
    if (model_objects.empty() && reference_model_groups.empty()) return;
#ifdef HAVE_ROOT
    CollectivePainter{model_objects, reference_model_groups, output_folder}.Run();
#else
    (void)output_folder;
    Logger::Log(LogLevel::Warning, "CollectivePainter requires a ROOT-enabled build to write PDFs.");
#endif
}

} // namespace rhbm_gem::core
