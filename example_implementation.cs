#:package Unipi.Nancy@1.3.0
#:package Unipi.Nancy.Plots.ScottPlot@1.0.4

using System.IO;
using Unipi.Nancy.NetworkCalculus;
using Unipi.Nancy.MinPlusAlgebra;
using Unipi.Nancy.Numerics;
using Unipi.Nancy.Plots.ScottPlot;

/*This file-based app contains an example of implementation of the method described in the paper "Tight worst-case arrival constraints fpr demultiplexed flows",  
aimed at deriving tight worst-case bounds on the temporal behavior of flows originating from the demultiplexing of an aggregate according to a given demultiplexing scheme*/


/*The method maxSpatialArrangementCurve_basic computes the maximum spatial arrangement curve $\Omega_{M,\text{toi}}(b)$ as in Theorem 4, 
given $N^{\min}$ and $N^{\max}_{\text{toi}}$.
*/

Curve maxSpatialArrangementCurve_Basic(Rational N_min, Rational N_max_toi) {

    return new Curve(
        baseSequence: new Sequence(new Element[]
        {
            new Point(time: 0, value: 0),
            new Segment(startTime: 0, endTime: 2*N_max_toi, rightLimitAtStartTime:0, slope: 1),
            new Point(2*N_max_toi, 2*N_max_toi),
            new Segment(2*N_max_toi,  N_max_toi + N_min, 2*N_max_toi, 0)
        }),
        pseudoPeriodStart: N_max_toi,
        pseudoPeriodLength: N_min,
        pseudoPeriodHeight: N_max_toi
    );
}

/*The method maxSpatialArrangementCurve_OffsetAware computes the maximum spatial arrangement curve $\Omega_{M,\text{toi}}(b)$ as in Theorem 9, 
given $N^{\min}$, $N^{\max}_{\text{toi}}$ and the offset parameters $N^{s}_{!\text{toi}}$ and $N^{e}_{!\text{toi}}$.*/

Curve maxSpatialArrangementCurve_OffsetAware(Rational N_min, Rational N_max_toi, Rational N_s_non_toi, Rational N_e_non_toi) {

    Rational N_min_conditioned = Rational.Max(N_min, N_max_toi + N_s_non_toi + N_e_non_toi);

    return new Curve(
        baseSequence: new Sequence(new Element[]
        {
            new Point(time: 0, value: 0),
            new Segment(startTime: 0, endTime: N_max_toi, rightLimitAtStartTime:0, slope: 1),
            new Point(N_max_toi, N_max_toi),
            new Segment(N_max_toi,  N_max_toi + N_e_non_toi + N_s_non_toi, N_max_toi, 0),
            new Point(N_max_toi + N_e_non_toi + N_s_non_toi, N_max_toi),
            new Segment(N_max_toi + N_e_non_toi + N_s_non_toi, 2*N_max_toi + N_e_non_toi + N_s_non_toi, N_max_toi, 1),
            new Point(2*N_max_toi + N_e_non_toi + N_s_non_toi, 2*N_max_toi),
            new Segment(2*N_max_toi + N_e_non_toi + N_s_non_toi, N_max_toi + N_e_non_toi + N_min_conditioned, 2*N_max_toi, 0)
        }),
        pseudoPeriodStart: N_max_toi + N_e_non_toi,
        pseudoPeriodLength: N_min_conditioned,
        pseudoPeriodHeight: N_max_toi
    );
}

/*
The method maxQthSubsetWiseSpatialArrangementCurve computes the $q$-th subset-wise maximum spatial arrangement curve $\Omega^{q}_{M,\text{toi}}(b)$ as in Theorem 12,
given cycle parameters $N^{\min}$, $N^{\max}$ and a given number of subsets each one characterized by its triple of parameters 
($N^{\max}_{\text{toi}, k}, N^{s}_{!toi, k}, n^{e}_{!toi.k}$).
*/

Curve maxQthSubsetWiseSpatialArrangementCurve(Rational N_min, Rational[] N_max_toi_k, Rational[] N_s_non_toi_k, Rational[] N_e_non_toi_k, int q) {

    Rational sum_N_max_toi = 0;

    for (int i = 0; i < N_max_toi_k.Length; i++)
        sum_N_max_toi += N_max_toi_k[i];

    int n_subsets = N_max_toi_k.Length;

    Rational[] gaps = new Rational[n_subsets];

    for (int i = 0; i < n_subsets-1; i++) {
        gaps[i] = N_e_non_toi_k[i] + N_s_non_toi_k[i+1];
    }

    Rational sum_gaps_to_p_minus_1 = 0;

    for (int i = 0; i < n_subsets-1; i++) {

        sum_gaps_to_p_minus_1 += gaps[i];
    }

    gaps[n_subsets - 1] = Rational.Max(N_e_non_toi_k[n_subsets-1] + N_s_non_toi_k[0], N_min - sum_N_max_toi - sum_gaps_to_p_minus_1);

    Rational last_gap_transient = N_s_non_toi_k[0] + N_e_non_toi_k[n_subsets-1];

    Rational pseudoPeriodStart = 0;
    Rational transientHeight = 0;

    Sequence Omega_M_toi_q_seq = new Sequence(new Element[]{new Point(0,0)});
    List<Element> Omega_M_toi_q_list = Omega_M_toi_q_seq.Elements.ToList<Element>();

    Rational current_point_x = 0;
    Rational current_point_y = 0;

    for (int i = q; i < n_subsets-1; i++) {
        //transient
        
        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + N_max_toi_k[i], current_point_y, 1)}));
        current_point_x += N_max_toi_k[i];
        current_point_y += N_max_toi_k[i];

        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));
        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + gaps[i], current_point_y, 0)}));
        
        current_point_x += gaps[i];

        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));
    }

    Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + N_max_toi_k[n_subsets-1], current_point_y, 1)}));
    current_point_x += N_max_toi_k[n_subsets-1];
    current_point_y += N_max_toi_k[n_subsets-1];

    Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));
    Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + last_gap_transient, current_point_y, 0)}));

    current_point_x += last_gap_transient;

    Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));

    pseudoPeriodStart = current_point_x;
    transientHeight = current_point_y;

    for (int i = 0; i < n_subsets; i++) {
        //pseudo_period
        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + N_max_toi_k[i], current_point_y, 1)}));
        current_point_x += N_max_toi_k[i];
        current_point_y += N_max_toi_k[i];

        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));
        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Segment(current_point_x, current_point_x + gaps[i], current_point_y, 0)}));
        
        current_point_x += gaps[i];

        Omega_M_toi_q_seq = Sequence.Concat(Omega_M_toi_q_seq, new Sequence(new Element[]{new Point(current_point_x, current_point_y)}));
    }

    return new Curve(Omega_M_toi_q_seq, pseudoPeriodStart, current_point_x - pseudoPeriodStart, current_point_y - transientHeight);
}

//The method maxSpatialArrangementCurve_SubsetAware computes the maximum spatial arrangement curve $\Omega_{M,\text{toi}}(b)$ for the subset-aware method 
//as in Theorem 13, by taking the maximum over all the previously computed $q$-th subset-wise spatial arrangement curves. 

Curve maxSpatialArrangementCurve_SubsetAware(Curve[] Omega_M_toi_q_subset_aware) {

    return Curve.Maximum(Omega_M_toi_q_subset_aware);    
}

/*The method toiArrivalCurve computes the arrival curve for ToI traffic by composition between the maximum spatial arrangement curve for ToI traffic
 and the aggregate arrival curve; this holds for each of the three versions of the method, as stated in Theorems 8, 11 and 14.
*/

Curve toiArrivalCurve(Curve aggregateArrivalCurve, Curve maxSpatialArrangementCurve) {

    return Curve.Composition(maxSpatialArrangementCurve, aggregateArrivalCurve);
}

/*The method aggregateArrivalCurve_Eq31 builds the aggregate arrival curve used in the first numerical example of Section 6, Eq. (31):
  A(0)=0; A(t)=t/2+5 for 0<t<=2; A(t)=7+k for 2+2k<t<=3+2k; A(t)=t+4-k for 3+2k<t<=4+2k.
  The curve is ultimately pseudo-periodic, with period 2 and height 1, starting at t=3.*/

Curve aggregateArrivalCurve_Eq31() {

    return new Curve(
        baseSequence: new Sequence(new Element[]
        {
            new Point(time: 0, value: 0),
            new Segment(startTime: 0, endTime: 2, rightLimitAtStartTime: new Rational(5,1), slope: new Rational(1,2)),
            new Point(time: 2, value: 6),
            new Segment(startTime: 2, endTime: 3, rightLimitAtStartTime: 7, slope: 0),
            new Point(time: 3, value: 7),
            new Segment(startTime: 3, endTime: 4, rightLimitAtStartTime: 7, slope: 1),
            new Point(time: 4, value: 8),
            new Segment(startTime: 4, endTime: 5, rightLimitAtStartTime: 8, slope: 0)
        }),
        pseudoPeriodStart: 3,
        pseudoPeriodLength: 2,
        pseudoPeriodHeight: 1
    );
}

/*The method printWcdWcb computes and prints the worst-case delay (WCD) and worst-case backlog (WCB) of an arrival curve
  at a given service curve. The WCD is the horizontal deviation and the WCB is the vertical deviation.*/

void printWcdWcb(string label, Curve arrivalCurve, Curve serviceCurve) {

    Rational wcd = Curve.HorizontalDeviation(arrivalCurve, serviceCurve);
    Rational wcb = Curve.VerticalDeviation(arrivalCurve, serviceCurve);

    Console.WriteLine($"{label,-14} WCD = {wcd,-10} WCB = {wcb}");
}

//Numerical example.
//The following code block contains the parameter set-up; it coincides with the one listed in Section 6, Table 2

//4 subset
//Parameter configuration

Rational N_min = 15;
Rational N_max = 25;


//Subset-aware specific parameters
Rational[] N_max_toi_k = new Rational[]{new Rational(25,16), new Rational(25,16), new Rational(25,16), new Rational(25,16)};
Rational[] N_s_non_toi_k = new Rational[]{new Rational(3,1), new Rational(9,8), new Rational(5,24), new Rational(5,2)};
Rational[] N_e_non_toi_k = new Rational[]{new Rational(3,8), new Rational(5,24), new Rational(15,4), new Rational(15,4)};

Rational N_max_toi = 0;

//Computing overall N_max_toi for basic method
for (int i = 0; i < N_max_toi_k.Length; i++) {
    N_max_toi += N_max_toi_k[i];
}

//Offset-aware specific parameters
Rational N_s_non_toi = N_s_non_toi_k[0];
Rational N_e_non_toi = N_e_non_toi_k[N_e_non_toi_k.Length-1]; 

int n_subsets = N_max_toi_k.Length;

//Aggregate arrival curve: leaky-bucket with burst equal to 15 and rate equal to 10

var alpha = new SigmaRhoArrivalCurve(15,10);

var plotBytes = ScottPlots.ToScottPlotImage(alpha);
var plotPath = Path.GetFullPath("aggregate_arrival_curve.png");
File.WriteAllBytes(plotPath, plotBytes);

//Computing max spatial arrangement curve with basic method
Curve Omega_M_toi_basic = maxSpatialArrangementCurve_Basic(N_min, N_max_toi);

//Computing ToI arrival curve with basic method
Curve alpha_toi_basic = toiArrivalCurve(alpha, Omega_M_toi_basic);

plotBytes = ScottPlots.ToScottPlotImage(alpha_toi_basic);
plotPath = Path.GetFullPath("alpha_toi_basic.png");
File.WriteAllBytes(plotPath, plotBytes);

plotBytes = ScottPlots.ToScottPlotImage(Omega_M_toi_basic);
plotPath = Path.GetFullPath("omega_M_toi_basic.png");
File.WriteAllBytes(plotPath, plotBytes);

//Computing max spatial arrangement curve with offset-aware method
Curve Omega_M_toi_offsetAware = maxSpatialArrangementCurve_OffsetAware(N_min, N_max_toi, N_s_non_toi, N_e_non_toi);

//Comuting ToI arrival curve with offset-aware method
Curve alpha_toi_offsetAware = toiArrivalCurve(alpha, Omega_M_toi_offsetAware);

plotBytes = ScottPlots.ToScottPlotImage(alpha_toi_offsetAware);
plotPath = Path.GetFullPath("alpha_toi_offsetaware.png");
File.WriteAllBytes(plotPath, plotBytes);

plotBytes = ScottPlots.ToScottPlotImage(Omega_M_toi_offsetAware);
plotPath = Path.GetFullPath("omega_M_toi_offsetaware.png");
File.WriteAllBytes(plotPath, plotBytes);

//Computing n_subset subset-wise maximum spatial arrangement curves
Curve[] Omega_M_toi_q_subset_aware = new Curve[n_subsets];

for (int i = 0; i < n_subsets; i++)
    Omega_M_toi_q_subset_aware[i] = maxQthSubsetWiseSpatialArrangementCurve(N_min, N_max_toi_k, N_s_non_toi_k, N_e_non_toi_k, i);

//Computing maximum spatial arrangement curve for subset-aware method
Curve Omega_M_toi_subset_aware = maxSpatialArrangementCurve_SubsetAware(Omega_M_toi_q_subset_aware);

//Computing ToI arrival curve with subset-aware method
Curve alpha_toi_subset_aware = toiArrivalCurve(alpha, Omega_M_toi_subset_aware);

plotBytes = ScottPlots.ToScottPlotImage(alpha_toi_subset_aware);
plotPath = Path.GetFullPath("alpha_toi_subsetaware.png");
File.WriteAllBytes(plotPath, plotBytes);

plotBytes = ScottPlots.ToScottPlotImage(Omega_M_toi_subset_aware);
plotPath = Path.GetFullPath("omega_M_toi_subsetaware.png");
File.WriteAllBytes(plotPath, plotBytes);

//----------------------------------------------------------------------------------------------------------------------
// Results of Table 3 (Section 6).
// The aggregate arrival curve is the one in Eq. (31), and the service curve is beta_{2.5,40}.
//----------------------------------------------------------------------------------------------------------------------

Curve alpha_Eq31 = aggregateArrivalCurve_Eq31();

if (alpha_Eq31.ValueAt(2) != new Rational(6,1) ||
    alpha_Eq31.RightLimitAt(2) != new Rational(7,1) ||
    alpha_Eq31.ValueAt(4) != new Rational(8,1)) {

    throw new Exception("Eq. (31) check failed: expected alpha(2)=6, alpha(2+)=7 and alpha(4)=8.");
}

var beta_2_5_40 = new RateLatencyServiceCurve(rate: new Rational(5,2), latency: 40);

Curve alpha_toi_basic_Eq31 = toiArrivalCurve(alpha_Eq31, Omega_M_toi_basic);
Curve alpha_toi_offsetAware_Eq31 = toiArrivalCurve(alpha_Eq31, Omega_M_toi_offsetAware);
Curve alpha_toi_subset_aware_Eq31 = toiArrivalCurve(alpha_Eq31, Omega_M_toi_subset_aware);

Console.WriteLine();
Console.WriteLine("Table 3: WCD and WCB at beta_{2.5,40} (aggregate curve from Eq. (31))");
Console.WriteLine("--------------------------------------------------------------------");
printWcdWcb("baseline", alpha_Eq31, beta_2_5_40);
printWcdWcb("basic", alpha_toi_basic_Eq31, beta_2_5_40);
printWcdWcb("offset-aware", alpha_toi_offsetAware_Eq31, beta_2_5_40);
printWcdWcb("subset-aware", alpha_toi_subset_aware_Eq31, beta_2_5_40);

//----------------------------------------------------------------------------------------------------------------------
// Data used to derive Figure 14, scenario 1 (Section 6).
// Arrival curve of the aggregate: alpha = gamma_{15,10}. ToI served by beta_{R,0}.
// The ToI arrival curves are the same already used in the first numerical example.
//----------------------------------------------------------------------------------------------------------------------

Console.WriteLine();
Console.WriteLine("Figure 14, scenario 1: ToI WCD as a function of R (beta_{R,0})");
Console.WriteLine("method,R,WCD");

Rational[] ratesBaselineScenario1 = new Rational[] { 10, 12, 15, 20, 25, 30, 35, 40 };
Rational[] ratesToIScenario1 = new Rational[] { new Rational(67,16), 5, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40 };
Rational[] ratesSubsetAwareScenario1 = new Rational[] { 3, new Rational(67,16), 5, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40 };

void printWcdScan(string method, Curve arrivalCurve, Rational[] rates) {

    foreach (Rational R in rates) {
        var beta_R_0 = new RateLatencyServiceCurve(rate: R, latency: 0);
        Rational wcd = Curve.HorizontalDeviation(arrivalCurve, beta_R_0);
        Console.WriteLine($"{method},{R},{wcd}");
    }
}

printWcdScan("baseline", alpha, ratesBaselineScenario1);
printWcdScan("basic", alpha_toi_basic, ratesToIScenario1);
printWcdScan("offset-aware", alpha_toi_offsetAware, ratesToIScenario1);
printWcdScan("subset-aware", alpha_toi_subset_aware, ratesSubsetAwareScenario1);

//----------------------------------------------------------------------------------------------------------------------
// Data used to derive Figure 14, scenario 2 (Section 6).
// Flow 1 has arrival curve alpha_1 = gamma_{50,10} and shares beta_{R,0} with the ToI of an aggregate
// whose arrival curve is alpha_2 = gamma_{15,10}. The competing traffic has arrival curve theta, and the
// residual service curve for flow 1 is beta_1 = [beta_{R,0} - theta]^+.
//----------------------------------------------------------------------------------------------------------------------

var alpha_1 = new SigmaRhoArrivalCurve(50, 10);
var alpha_2 = new SigmaRhoArrivalCurve(15, 10);

Curve theta_basic = alpha_toi_basic;
Curve theta_offsetAware = alpha_toi_offsetAware;
Curve theta_subset_aware = alpha_toi_subset_aware;

Console.WriteLine();
Console.WriteLine("Figure 14, scenario 2: flow 1 WCD as a function of R (beta_{R,0} shared with ToI)");
Console.WriteLine("method,R,WCD");

Rational[] ratesBaselineScenario2 = new Rational[] { 20, 22, 25, 30, 35, 40, 45, 50 };
Rational[] ratesToIScenario2 = new Rational[] { new Rational(227,16), 16, 18, 20, 22, 25, 30, 35, 40, 45, 50 };
Rational[] ratesSubsetAwareScenario2 = new Rational[] { 13, new Rational(227,16), 16, 18, 20, 22, 25, 30, 35, 40, 45, 50 };

void printWcdScanWithCompetingTraffic(string method, Curve arrivalCurve, Curve competingArrivalCurve, Rational[] rates) {

    foreach (Rational R in rates) {
        var beta_R_0 = new RateLatencyServiceCurve(rate: R, latency: 0);
        Curve residualServiceCurve = beta_R_0.Addition(-competingArrivalCurve).ToNonNegative();
        Rational wcd = Curve.HorizontalDeviation(arrivalCurve, residualServiceCurve);
        Console.WriteLine($"{method},{R},{wcd}");
    }
}

printWcdScanWithCompetingTraffic("baseline", alpha_1, alpha_2, ratesBaselineScenario2);
printWcdScanWithCompetingTraffic("basic", alpha_1, theta_basic, ratesToIScenario2);
printWcdScanWithCompetingTraffic("offset-aware", alpha_1, theta_offsetAware, ratesToIScenario2);
printWcdScanWithCompetingTraffic("subset-aware", alpha_1, theta_subset_aware, ratesSubsetAwareScenario2);
