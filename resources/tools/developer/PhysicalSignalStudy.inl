// Four fixed sites-per-label permutations on each of four independently rotated parent geometries.
constexpr std::array kPhysicalConditions{
    SignalCondition{"PR0",6.2,.50,0,1.,0,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR1",6.2,.50,0,1.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR2-blur-045",6.2,.50,0,1.,1,false,false,Response::NeutralFiveGaussian,1.,.45},
    SignalCondition{"PR2-blur-075",6.2,.50,0,1.,1,false,false,Response::NeutralFiveGaussian,1.,.75},
    SignalCondition{"PR3-fine",6.2,.35,0,1.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR3-coarse",6.2,.75,0,1.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR4-noise5",6.2,.50,.05,1.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR5-close",1.8,.50,0,1.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR6-double",6.2,.50,0,2.,1,false,false,Response::NeutralFiveGaussian},
    SignalCondition{"PR6-normalized",6.2,.50,0,1.,1,false,true,Response::NeutralFiveGaussian},
    SignalCondition{"PR6-normalized-half",6.2,.50,0,.5,1,false,true,Response::NeutralFiveGaussian}
};

double PhysicalResponse(const SignalCondition & condition, const SignalSite & site, double square,
    const ElectricPotential & neutral)
{
    auto response = site;
    if (condition.control == 0) response.label = 0;
    return condition.scale * SignalValue(condition.response,response,square,&neutral);
}

void WriteNeutralPairs(std::ostream & out, const SignalCondition & condition, std::string_view parent, int serial,
    const MatchedFitCounterfactual & observations, const ElectricPotential & neutral)
{
    for (unsigned a = 0; a < 4; ++a)
        for (unsigned b = a+1; b < 4; ++b)
        {
            const auto & x = observations.fits[a];
            const auto & y = observations.fits[b];
            const bool available = x && y;
            using Boundary = joint_component::WidthBoundaryStatus;
            const bool interior = available && x->boundary == Boundary::Interior && y->boundary == Boundary::Interior;
            double truth{}, fitted{}, residual{}, norm{};
            for (const auto square : observations.support)
            {
                const auto physical_a = PhysicalResponse(condition,SignalSite{{},a,{}},square,neutral);
                const auto physical_b = PhysicalResponse(condition,SignalSite{{},b,{}},square,neutral);
                const auto diff = physical_a - physical_b;
                truth += diff*diff;
                norm += (physical_a*physical_a + physical_b*physical_b) / 2;
                if (!available) continue;
                const auto predict = [&](const auto & point, unsigned label) {
                    return SignalValue(Response::Matched,
                        SignalSite{{},label,{point.amplitude,point.width,point.charge}},square);
                };
                const auto fit = predict(*x,a)-predict(*y,b);
                fitted += fit*fit;
                residual += (diff-fit)*(diff-fit);
            }
            out << condition.name << ',' << parent << ',' << serial << ',' << Label(kSignalElements[a]) << ','
                << Label(kSignalElements[b]) << ',' << observations.support.size() << ',' << available << ','
                << interior << ',' << std::sqrt(truth) << ',' << std::sqrt(norm) << ',';
            if (available)
                out << std::sqrt(fitted) << ',' << std::sqrt(residual) << ',' << std::abs(x->amplitude-y->amplitude)
                    << ',' << std::abs(x->width-y->width) << ',' << std::abs(x->charge-y->charge);
            else out << ",,,,";
            out << '\n';
        }
}

void WritePhysicalOracle(std::ostream & out, const SignalCondition & condition, std::string_view key,
    const AtomObject & atom, const JointAnalysisResult & joint, const JointSignalRun & run,
    std::span<const SignalSite> sites, const ElectricPotential & neutral, double divisor)
{
    const auto estimated = ExtractObservedTail(joint,run,atom);
    const auto id = atom.GetSerialID();
    out << condition.name << ',' << key << ',' << id << ',' << estimated.available[0]
        << ',' << estimated.available[1] << ',';
    Optional(out,estimated.observed.value); out << ',';
    if (!estimated.observed.value || !estimated.fitted.value)
    {
        out << ",,," << estimated.failure << '\n';
        return;
    }
    const auto local = AtomLocalPotentialView::For(atom);
    auto samples = local.GetPostFitPeeling()->samples;
    for (auto & sample : samples)
    {
        if (!sample.response) continue;
        double neighbors{};
        for (std::size_t i = 0; i < sites.size(); ++i)
        {
            if (i+1 == static_cast<std::size_t>(id)) continue;
            const auto & site = sites[i];
            const auto square = simulation::SupportSquare(sample.observation.position,site.position);
            neighbors += PhysicalResponse(condition,site,square,neutral)/divisor;
        }
        sample.response = sample.observation.map_value - neighbors;
    }
    const auto oracle = PairedTailFractions(samples,*local.GetJointStageEstimate().point);
    Optional(out,oracle.observed.value); out << ',';
    Optional(out,oracle.fitted.value); out << ',';
    Optional(out,oracle.difference.value); out << ',' << oracle.failure << '\n';
}
