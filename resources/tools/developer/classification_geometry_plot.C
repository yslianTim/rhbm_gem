#include <TCanvas.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLegend.h>
#include <TLine.h>

#include <algorithm>
#include <array>
#include <fstream>
#include <stdexcept>
#include <string>

void classification_geometry_plot(const char * input, const char * output)
{
    constexpr std::array elements{'C', 'N', 'O', 'S'};
    constexpr std::array colors{kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 2};
    std::array<TGraph, elements.size()> points;
    std::ifstream data(input);
    if (!data) throw std::runtime_error("Cannot open geometry points");
    std::string element;
    double d{}, s{}, xmax{2.}, ymax{8.};
    while (data >> element >> d >> s)
    {
        for (std::size_t i = 0; i < elements.size(); ++i)
            if (element == std::string(1, elements[i])) points[i].AddPoint(d, s);
        xmax = std::max(xmax, d);
        ymax = std::max(ymax, s);
    }
    TCanvas canvas("geometry", "Deposited geometry", 1080, 760);
    canvas.SetLeftMargin(.12);
    canvas.SetBottomMargin(.12);
    auto * frame = canvas.DrawFrame(0., 0., xmax * 1.03, ymax * 1.03);
    frame->SetTitle("Deposited C/N/O/S coordinates;Closest neighbor distance d (#AA);Neighbor distance sum S (#AA)");
    std::array<TLine, 6> guides;
    for (std::size_t i = 0; i < guides.size(); ++i)
    {
        const auto slope = static_cast<double>(i + 1);
        const auto x = std::min(xmax, ymax / slope);
        guides[i].SetX2(x);
        guides[i].SetY2(slope * x);
        guides[i].SetLineColor(kGray + 1);
        guides[i].SetLineStyle(2);
        guides[i].Draw();
    }
    TLegend legend(.72, .65, .9, .9);
    legend.AddEntry(&guides.front(), "S = n d, n = 1-6", "l");
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        points[i].SetMarkerStyle(20);
        points[i].SetMarkerSize(.33);
        points[i].SetMarkerColorAlpha(colors[i], .45);
        points[i].Draw("P SAME");
        legend.AddEntry(&points[i], std::string(1, elements[i]).c_str(), "p");
    }
    legend.Draw();
    canvas.SaveAs(output);
}
