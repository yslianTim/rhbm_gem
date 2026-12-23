#include <rhbm_gem/core/PainterFunctions.hpp>

#include <rhbm_gem/data/object/AtomLocalPotentialView.hpp>
#include <rhbm_gem/data/object/AtomObject.hpp>
#include <rhbm_gem/data/object/ModelObject.hpp>
#include <rhbm_gem/utils/domain/FilePathHelper.hpp>
#include <rhbm_gem/utils/domain/Logger.hpp>

#include "detail/PotentialPlotBuilder.hpp"
#include "detail/PainterModelValidation.hpp"

#ifdef HAVE_ROOT
#include <rhbm_gem/utils/domain/ROOTHelper.hpp>
#include <TStyle.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TColor.h>
#include <TF1.h>
#endif

#include <algorithm>
#include <vector>

namespace rhbm_gem {

namespace {

class AtomPainter
{
    std::vector<AtomObject *> m_atom_object_list;
    std::string m_output_label;
    std::string m_folder_path{ "./" };

public:
    AtomPainter(
        const core::ModelObjectList & model_objects,
        const std::string & output_folder);
    void Run();

private:
    void AddModel(ModelObject & data_object);
    void AppendAtomObject(AtomObject & data_object);
    void PaintAtomSamplingDataSummary(const std::string & name);
    void PaintAtomSamplingDataComparison(const std::string & name);
};

AtomPainter::AtomPainter(
    const core::ModelObjectList & model_objects,
    const std::string & output_folder) :
    m_folder_path{ path_helper::EnsureTrailingSlash(output_folder) }
{
    for (auto * model_object : model_objects)
    {
        AddModel(*model_object);
    }
}

void AtomPainter::AddModel(ModelObject & data_object)
{
    painter_internal::RequireLocalAnalyzedModel(data_object, "AtomPainter");
    if (std::ranges::none_of(data_object.GetSelectedAtoms(), [](const auto * atom) {
        return AtomLocalPotentialView::For(*atom).GetPostFitPeeling().has_value();
    }))
        Logger::Log(LogLevel::Warning, "Skipping peeled responses. Peeling requires potential_rhbm.");
    if (m_output_label.empty())
    {
        m_output_label = path_helper::EnsureSanitizedTag(data_object.GetKeyTag());
    }
    for (auto * atom : data_object.GetSelectedAtoms())
    {
        AppendAtomObject(*atom);
    }
}

void AtomPainter::AppendAtomObject(AtomObject & data_object)
{
    if (!AtomLocalPotentialView::For(data_object).IsAvailable()) return;
    m_atom_object_list.push_back(&data_object);
}

void AtomPainter::Run()
{
    Logger::Log(LogLevel::Info, "AtomPainter::Run() called.");
    Logger::Log(LogLevel::Info, "Folder path: " + m_folder_path);
    Logger::Log(LogLevel::Info, "Number of atom objects to be painted: "
                + std::to_string(m_atom_object_list.size()));

    auto label{ m_output_label.empty() ? std::string("atom") : m_output_label };
    label += ".pdf";
    
    PaintAtomSamplingDataSummary("atom_sampling_data_summary" + label);
    PaintAtomSamplingDataComparison("atom_sampling_data_comparison" + label);
}

void AtomPainter::PaintAtomSamplingDataSummary(const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "AtomPainter::PaintAtomSamplingDataSummary");

    #ifdef HAVE_ROOT

    gStyle->SetLineScalePS(2.0);
    gStyle->SetGridColor(kGray);

    auto canvas{ root_helper::CreateCanvas("test","", 1500, 750) };
    root_helper::SetCanvasDefaultStyle(canvas.get());
    root_helper::PrintCanvasOpen(canvas.get(), file_path);
    for (auto atom_object : m_atom_object_list)
    {
        const auto entry_view{ AtomLocalPotentialView::For(*atom_object) };
        if (!entry_view.IsAvailable()) continue;
        const auto & stage = entry_view.GetJointStageEstimate();
        if (stage.source.method != EstimateMethod::JointComponents || stage.source.role != FittingRole::OutputTarget) continue;
        canvas->Clear(); canvas->cd();
        auto builder=std::make_unique<PotentialPlotBuilder>(atom_object);
        auto sampling_graph=builder->CreateDistanceToResponseGraph(DistanceResponseSource::AllSampling);
        auto peeled_response_graph=builder->CreateDistanceToResponseGraph(DistanceResponseSource::PeeledObservation);
        sampling_graph->SetTitle(("Joint components: atom " + std::to_string(atom_object->GetSerialID()) + ";Radial distance (Angstrom);Response").c_str());
        root_helper::SetMarkerAttribute(sampling_graph.get(),20,0.7f,kGray+1);
        if (sampling_graph->GetN()>0) sampling_graph->Draw("AP");
        else canvas->DrawFrame(0,-1,2,1,"Joint samples unavailable;Radial distance (Angstrom);Response");
        root_helper::SetMarkerAttribute(peeled_response_graph.get(),20,0.7f,kBlue);
        peeled_response_graph->Draw("P SAME");
        auto curve=builder->CreateAtomLocalGausFunctionFinal();
        auto legend=root_helper::CreateLegend(0.55,0.68,0.95,0.94,false);
        if (sampling_graph->GetN()>0) legend->AddEntry(sampling_graph.get(),"Raw sampling values","p");
        if(entry_view.GetPostFitPeeling()) legend->AddEntry(peeled_response_graph.get(),"Peeled response (individual target charge retained)","p");
        if(curve) {root_helper::SetLineAttribute(curve.get(),1,2,kRed); curve->Draw("SAME"); legend->AddEntry(curve.get(),"Joint Second: Gaussian + charge C","l");}
        else legend->AddEntry(static_cast<TObject *>(nullptr),("Second unavailable: " + entry_view.GetJointStageEstimate().reason).c_str(), "");
        legend->Draw();
        root_helper::PrintCanvasPad(canvas.get(),file_path);
        canvas->Clear();
    }

    root_helper::PrintCanvasClose(canvas.get(), file_path);
    #endif
}

void AtomPainter::PaintAtomSamplingDataComparison(const std::string & name)
{
    auto file_path{ m_folder_path + name };
    Logger::Log(LogLevel::Info, "AtomPainter::PaintAtomSamplingDataComparison");

}

} // namespace

namespace core {

void PaintAtom(const ModelObjectList & model_objects, const std::string & output_folder)
{
    AtomPainter painter{ model_objects, output_folder };
    painter.Run();
}

} // namespace core

} // namespace rhbm_gem
