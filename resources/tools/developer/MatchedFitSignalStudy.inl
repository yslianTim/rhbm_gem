json::object PreregisterMatchedFit(std::string_view revision, const MatchedFitShapes & shapes,
    double construction_seconds)
{
    json::array conditions, coefficients, tangent;
    for (const auto & row : kMatchedFitConditions)
        conditions.push_back(json::object{{"id",row.name},{"strength",row.scale},{"grid",row.spacing},
            {"noise_fraction",row.noise},{"distance",row.distance}});
    for (unsigned i = 0; i < shapes.directions.size(); ++i)
    {
        coefficients.push_back(json::value_from(std::vector<double>(shapes.directions[i].data(),
            shapes.directions[i].data()+kRadialCenters.size())));
        tangent.push_back(shapes.tangent_fraction[i]);
    }
    auto document = json::object{
        {"revision",revision},{"contract","matched-fit-signal-v1"},{"study_status","exploratory synthetic classes"},
        {"baseline",json::value_from(kMatchedFitBaseline.parameters)},
        {"basis_centers",json::value_from(kRadialCenters)},{"basis_width",kRadialWidth},{"cutoff",kSignalCutoff},
        {"basis","even radial Gaussian bumps with cubic taper in squared radius"},
        {"design_support",json::object{{"grid",.5},{"center",json::array{.11,.23,.40}}}},
        {"objective","parent-normalized-half-rss-v1; equal support weights up to common parent observation-norm scaling"},
        {"jacobian_columns",json::array{"A","log_tau","C"}},{"relative_rank_threshold",1e-10},
        {"rank",shapes.rank},{"basis_constraint_singular_values",json::value_from(
            std::array{shapes.singular_values(0),shapes.singular_values(1),shapes.singular_values(2)})},
        {"design_tangent_fraction",std::move(tangent)},
        {"coefficients",std::move(coefficients)},{"construction_seconds",construction_seconds},
        {"parents",kSignalParents},{"rotations",kSignalRotations},{"targets_per_map",kSignalSites},
        {"assignment_seed",kAssignmentSeed},{"noise_seed",kNoiseSeed},
        {"parent_geometry","rotation 0.06*(parent-1.5) rad and translation (0.137,0.089,0.073)*parent angstrom"},
        {"aliases","four controlled classes physically unrelated to C/N/O/S element potentials"},
        {"classification","K0 k=15 T0/S0 and preregistered reference-floor sensitivity, leave one synthetic parent out"},
        {"reference_floor",json::object{{"Y0",json::array{.216,.021,.006}},{"Y2",json::array{.03,.03,.0004083333333333333}},
            {"Y5",json::array{.03,.03,.01}},{"YC",json::array{.03,.03,.01,.01}},
            {"Y6",json::array{.03,.03,.01,.01}},{"Y7",json::array{.03,.03,.01,.01}}}},
        {"qualification","full qualified accepted fits, positive amplitude, interior width; paired original active support equality"},
        {"parameter_reference_scales",json::value_from(kMatchedFitReference)},
        {"dimensionless_pair_parameter_margin",kMatchedFitMargin},{"minimum_true_contrast_over_baseline",kMatchedFitMinContrast},
        {"max_fitted_over_true_distance",kMatchedFitMaxResponseFraction},
        {"min_residual_over_true_distance",kMatchedFitMinResidualFraction},
        {"signed_profile_activation","MF1 needs at least 90 percent of all pairs passing, with >= 90 percent in each parent; estimated observations and matched fitted controls require valid paired support"},
        {"conditions",std::move(conditions)}};
    return document;
}

struct MatchedFitCounterfactual
{
    std::array<std::optional<AcceptedSignalPoint>,4> fits;
    std::vector<double> support;
    std::vector<std::string> rows;
};

void WritePhysicalPairs(std::ostream & out, const SignalCondition & condition, std::string_view parent, int serial,
    const MatchedFitCounterfactual & observed, const MatchedFitShapes & shapes)
{
    const auto & support = observed.support;
    for (unsigned a = 0; a < 4; ++a)
        for (unsigned b = a+1; b < 4; ++b)
        {
            auto x = kMatchedFitBaseline, y = kMatchedFitBaseline;
            x.label = a;
            y.label = b;
            const auto & fit_a = observed.fits[a];
            const auto & fit_b = observed.fits[b];
            using Boundary = joint_component::WidthBoundaryStatus;
            const bool interior = fit_a && fit_b && fit_a->boundary == Boundary::Interior
                && fit_b->boundary == Boundary::Interior && fit_a->amplitude > 0. && fit_b->amplitude > 0.;
            if (fit_a) x.parameters = {fit_a->amplitude,fit_a->width,fit_a->charge};
            if (fit_b) y.parameters = {fit_b->amplitude,fit_b->width,fit_b->charge};
            double baseline{}, truth{}, fit{}, residual{};
            for (const auto square : support)
            {
                const auto base = SignalValue(Response::Matched,kMatchedFitBaseline,square);
                const auto gap = condition.scale*MatchedFitBasis(square).dot(shapes.directions[a]-shapes.directions[b]);
                const auto difference = SignalValue(Response::Matched,x,square)-SignalValue(Response::Matched,y,square);
                baseline += base*base;
                truth += gap*gap;
                fit += difference*difference;
                residual += (gap-difference)*(gap-difference);
            }
            const auto d_true = std::sqrt(truth);
            const auto d_fit = std::sqrt(fit);
            const auto d_residual = std::sqrt(residual);
            const auto d_base = std::sqrt(baseline);
            std::array<double,3> normalized{};
            for (unsigned i = 0; i < normalized.size(); ++i)
                normalized[i] = std::abs(x.parameters[i]-y.parameters[i])/kMatchedFitReference[i];
            const bool contrast = d_base > 0. && d_true/d_base >= kMatchedFitMinContrast;
            const bool equivalent = interior && std::ranges::max(normalized) <= kMatchedFitMargin;
            const bool qualified = contrast && equivalent && d_fit <= kMatchedFitMaxResponseFraction*d_true
                && d_residual >= kMatchedFitMinResidualFraction*d_true;
            out << condition.name << ',' << parent << ',' << serial << ',' << a << ',' << b << ',' << support.size()
                << ',' << d_true << ',' << d_base << ',' << (fit_a && fit_b) << ',' << interior << ',';
            if (fit_a && fit_b)
                out << normalized[0] << ',' << normalized[1] << ',' << normalized[2] << ',' << d_fit << ',' << d_residual;
            else out << ",,,,";
            out << ',' << contrast << ',' << equivalent << ',' << qualified << '\n';
        }
}
