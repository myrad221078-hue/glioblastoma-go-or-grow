package MyCode;

import HAL.GridsAndAgents.AgentGrid2D;
import HAL.GridsAndAgents.AgentSQ2Dunstackable;
import HAL.GridsAndAgents.PDEGrid2D;
import HAL.Gui.GifMaker;
import HAL.Gui.GridWindow;
import HAL.Gui.UIGrid;
import HAL.Rand;
import HAL.Tools.FileIO;
import HAL.Util;
import java.util.Arrays;
import static HAL.Util.RGB;
import static HAL.Util.RGB256;




public class Tumor_Model extends AgentGrid2D<Tumor_Cell> {

    //3 Treatment Modes
    public enum TreatmentMode{
        NO_DRUG, //No treatment
        METRONOMIC_DRUG, //Continuous drug application
        PULSED_DRUG //Pulsed cycle, drug on/drug off periods
    }

    public TreatmentMode treatmentMode;

    public int cellStepIntervalHours = 24;
    public int outputIntervalHours=2;

    public static final double PIXEL_SIZE_UM = 20.0;
    public static final double VESSEL_RADIUS_UM = 20.0;
    public static final int VESSEL_RADIUS_PX = (int) Math.round(VESSEL_RADIUS_UM / PIXEL_SIZE_UM);
    public static final double CAPILLARY_SPACING_UM = 80.0;
    public static final int CAPILLARY_SPACING_PX = (int) Math.round(CAPILLARY_SPACING_UM / PIXEL_SIZE_UM);

    public static double QUIESCENT_STAY_BOOST = 1.5;
    public static double PHENOTYPE_SWITCH_COMMITMENT = 5.0; // consecutive same-direction draws required before a Go<->Grow switch commits -- was hardcoded as 5 in Tumor_Cell.Step()
    public static double PHENOTYPE_SWITCH_COST = 20.0;      // ATP cost paid when a phenotype switch commits -- was hardcoded as 20 in Tumor_Cell.Step()
    public static double PAYOFF_SELECTION_STRENGTH = 0.01;

    // ===== PHENOTYPIC SPECTRUM (continuous go-grow trait) =====
    // When PHENOTYPE_CONTINUOUS is true, every cell carries a trait g in [0,1]: the share of its
    // effort spent migrating (0 = pure Grow, 1 = pure Go). A cell can do both at once. When false
    // (default) the original binary Go/Grow model runs unchanged.
    public static boolean PHENOTYPE_CONTINUOUS = false;
    // Shape of the go-grow trade-off, in ATP units. Payoff of a cell with trait g:
    //   pi(g) = (1-g)*pi_Grow + g*pi_Go + TRADEOFF_CURVATURE * g*(1-g)
    // > 0: doing both is efficient (concave trade-off) -> favours an intermediate spectrum.
    // < 0: doing both is wasteful (convex trade-off)  -> can split the population into Go and Grow
    //      specialists (evolutionary branching), i.e. the dichotomy can EMERGE.
    // = 0: linear trade-off.
    public static double TRADEOFF_CURVATURE = 0.0;
    public static double PLASTICITY_RATE = 0.05;   // max change in g per cell step, driven by payoff gradient
    public static double PLASTICITY_NOISE = 0.01;  // random drift in g per cell step
    public static double MUTATION_SD = 0.05;       // daughter g = parent g + N(0, MUTATION_SD)
    public static double INITIAL_G = 0.5;          // all cells start near one intermediate strategy...
    public static double INITIAL_G_SD = 0.05;      // ...so any split into Go and Grow has to emerge
    public static double MOVE_PROB_MAX = 0.5;      // movement probability of a pure-Go cell (g = 1)
    public static double clamp01(double x) { return x < 0 ? 0 : (x > 1 ? 1 : x); }  // Fermi/pairwise-comparison rule (Traulsen, Nowak & Pacheco 2006): higher = switching tracks the Go-vs-Grow payoff differential more deterministically, lower = more noise. Calibrated against this model's own payoff distribution (typical |diff| ~45-185).


    //Base vessel parameters
    public double vesselSourceBase=1.2;
    public double vesselSource;
    public double untreatedPerfusionMultiplier = 1.2;   // baseline perfusion (all arms)
    public double perfusionDrugReduction = 0.4;         // FIX 1: fractional perfusion loss at full drug effect (same for all arms)
    public double perfusionFloor = 0.35;

    // FIX 1: normalisation-window parameters (assumptions -- sweep them). E = drug effect (0..0.9).
    public double normPeakEffect = 0.45;   // drug effect at which normalisation is strongest
    public double normMaxGain = 0.35;      // max integrity gained by normalisation (0.5 -> 0.85)
    public double pruneHalfEffect = 0.72;  // drug effect at which pruning is half-maximal
    public double pruneMaxLoss = 0.45;     // max integrity lost to pruning
    public double pruneHill = 8.0;         // steepness of the pruning switch

    public double vesselTargetIntegrity(double drugEffect) {
        double e = Math.max(0.0, drugEffect);
        double norm = normMaxGain * (e / normPeakEffect) * Math.exp(1.0 - e / normPeakEffect);
        double prune = pruneMaxLoss * Math.pow(e, pruneHill) / (Math.pow(e, pruneHill) + Math.pow(pruneHalfEffect, pruneHill));
        return Math.max(0.2, Math.min(1.0, untreatedIntegrity + norm - prune));
    }


    //Drug scheduling + dosing
    public double drugDosePerTick = 2.15;

    public int drugOnDuration =96;
    public int drugOffDuration =240;

    //Drug Half Life (in hours). FIX 6: the old code used ln2/halfLife*2, so the true half-life was
    //half the labelled value (label 480 -> real 240 h). The label is now the real half-life; 240 h
    //keeps the drug's decay identical to before.
    public double drugHalfLife=240.0;
    public double drugEliminationRate = Math.log(2.0) / drugHalfLife;
    public double drugLevel = 0.0;
    // FIX 2: metronomic dose per hour. <= 0 (default) means "auto": deliver the same AVERAGE dose per
    // hour as the pulsed schedule (drugDosePerTick * on/(on+off)), so the two regimens differ only in
    // timing. Set a positive fraction (e.g. 0.3) to override.
    public double metronomicDoseFraction = -1.0;
    public double metronomicDosePerTick() {
        double f = metronomicDoseFraction > 0 ? metronomicDoseFraction
                : (double) drugOnDuration / (drugOnDuration + pulsedOffDuration());
        return drugDosePerTick * f;
    }


    //Drug Effect Parameters
    public double maxVesselReduction=0.90;
    public double drugEC50=60.0;

    //Chemo parameters
    public double chemoDosePerEvent = 120.0;                             // abstracted -- starting point, sweep against CHEMO_EC50
    public static final double CHEMO_HALF_LIFE_HOURS = 47.0;             // SN-38 plasma t1/2 (Mathijssen & Xie review)
    public static final double CHEMO_ELIMINATION_RATE = Math.log(2.0) / CHEMO_HALF_LIFE_HOURS;
    public static final int CHEMO_CYCLE_LENGTH_HOURS = 336;              // q2weeks, BRAIN trial cadence (Vredenburgh 2007 / Friedman 2009)
    public static final double CHEMO_TISSUE_CLEARANCE_RATE = 0.05;       // tunable, mirrors VEGF_CLEARANCE_RATE structurally -- not separately cited
    public static double CHEMO_EC50 = 30.0;                        // abstracted -- starting point
    public static double CHEMO_KILL_MAX = 0.15;                    // abstracted -- max per-tick death-prob contribution at saturating exposure
    public static double CHEMO_QUIESCENT_RESISTANCE_FACTOR = 0.15;

    //Michaelis-Menten oxygen consumption constants
    public static final double VMAX_GROW = 0.014;
    public static final double VMAX_GO   = 0.007;
    // FIX 3: consumption was ~100x smaller than vessel supply, so O2 was flat and no cell ever went
    // glycolytic. This scales both VMAX values (the Grow:Go ratio is unchanged).
    // Calibrated (with vesselOcclusionProbPerDay = 0.01) so an untreated tumour develops a hypoxic,
    // glycolytic core (~10% of cells by day 60) while still growing.
    public static double O2_CONSUMPTION_SCALE = 150.0;
    public static final double KM_O2     = 0.05;

    // reasoned estimate, not directly cited
    public static double CHEMO_GO_RESISTANCE_FACTOR = VMAX_GO / VMAX_GROW; // = 0.5 -- reuses this model's own Grow/Go oxygen-consumption ratio as a proxy for relative cycling activity, rather than an unrelated arbitrary constant. SN-38 is S-phase-dependent, so it should be less lethal to the less-proliferative Go strategy.
    // Immune pressure: a death-probability term standing in for T-cell killing. Two
    // literature-grounded gates, not a flat penalty -- (1) T-cell trafficking and effector
    // function require the same vascular perfusion oxidative tumor cells depend on, so
    // pressure is gated by local O2 the same way chemo/hypoxia effects already are; (2)
    // tumor-associated macrophages/microglia (TAMs) cluster in dense tumor tissue and
    // actively suppress local immunity, so local crowding shields against it. Deliberately
    // weak by default -- GBM is an immunologically "cold" tumor where ICI/TMZ monotherapy
    // fails clinically, and this should be a minor pressure unless swept upward on purpose.
    public static double IMMUNE_PRESSURE_MAX = 0.02;           // max additional per-step death prob at saturating O2, before TAM shielding
    public static final double IMMUNE_O2_HALF_SAT = 0.15;      // reuses this model's existing glycolytic/oxidative O2 cutoff as the half-saturation point
    public static double IMMUNE_TAM_SHIELDING_STRENGTH = 0.5;  // fraction by which fully-crowded (TAM-favorable) tissue reduces immune pressure

    public double chemoLevel = 0.0;
    private boolean chemoCourseAdhered = true;
    public int chemoTotalDoseEvents = 0;
    public int chemoMissedDoseEvents = 0;

    //Vessel structural remodeling
    public double vesselIntegrity = 0.75;
    public double untreatedIntegrity = 0.5;


    public double vesselRemodelRate = 0.03;
    public double vesselRegrowthRateMultiplier = 0.75;
    public double baselineLeakinessPenalty = 0.45;

    public double normalizationSweetSpot = 0.7;
    public double normalizationMaxBoost = 0.25;
    public double normalizationWidth = 0.2;

    // Chemo timing relative to the anti-angiogenic drug's vessel-remodeling state.
    // CONCURRENT reproduces the model's original always-dose-on-schedule behavior
    // exactly. WINDOW_TIMED tests Jain's normalization-window hypothesis directly:
    // does gating chemo delivery to the same "vessels are temporarily most efficient"
    // state that already earns a delivery-efficiency boost in
    // computeVesselEfficiencyComponents beat dosing on a fixed clock regardless of
    // vessel state?
    public enum ChemoSchedule {
        CONCURRENT,     // dose at every q2week checkpoint regardless of vessel state (original behavior)
        DELAYED_FIXED,  // same q2week cadence, shifted to start chemoPretreatmentDelay hours later
        WINDOW_TIMED    // only doses at a q2week checkpoint if vesselIntegrity is currently inside the normalization window
    }
    public ChemoSchedule chemoSchedule = ChemoSchedule.CONCURRENT; // default reproduces existing behavior exactly
    public int chemoPretreatmentDelay = 240; // hours before DELAYED_FIXED dosing begins -- reasoned starting point (roughly one anti-angiogenic pruning cycle), not separately cited

    // Kept as its own fields (initialized to the same values) rather than reading
    // normalizationSweetSpot/normalizationWidth directly, so the chemo-timing window
    // can be recalibrated independently later without touching the general
    // vessel-efficiency hub those feed.
    public double chemoWindowCenter = 0.7; // matches normalizationSweetSpot's current default
    public double chemoWindowWidth = 0.2;  // matches normalizationWidth's current default
    public long chemoWindowMissedCycles = 0; // WINDOW_TIMED only: q2week checkpoints skipped because integrity was outside the window



    //Pulsed dosing parameters
    boolean lastDrugOn=false;
    public double adherenceProbability=0.85;
    public double cumulativeDrugExposure=0.0;
    public double cumulativeScheduledDose=0.0;
    public double cumulativeDeliveredDose=0.0;
    private int toxicityHolidayTicksLeft=0;
    private boolean currentCourseAdhered=true;
    private boolean scheduledDrugOnPrev=false;
    public double toxicityEventProbPerCourse =
            1.0 - (1-0.103)*(1-0.037)*(1-0.015)*(1-0.041)*(1-0.073); // ≈24.3% over ~14 days
    public double toxicityEventProbPerDay =
            1.0 - Math.pow(1.0 - toxicityEventProbPerCourse, 1.0/14.0); // ≈2.0%/day, same cumulative risk
    public int toxicityHolidayDurationHours = 336; // placeholder -- no cited hold-duration figure found

    public int metronomicCourseDurationHours = 24;
    public int totalDoseEvents = 0;
    public int missedDoseEvents = 0;

    // FIX 3: raised from 0.001 -- vessel co-option then regression is how gliomas become hypoxic
    // (Holash et al. 1999, Science 284:1994). Applies only to vessels with tumour nearby.
    public double vesselOcclusionProbPerDay=0.01;
    public static  double OCCLUSION_INTEGRITY_REFERENCE = 0.5;   // integrity level vesselOcclusionProbPerDay is calibrated against (untreated baseline)
    public static  double OCCLUSION_INTEGRITY_SENSITIVITY = 2.0; // how strongly damaged vessels elevate occlusion risk -- reasoned, not cited; sweep this
    public static final double OCCLUSION_MULTIPLIER_MIN = 0.2;        // vessels never become fully thrombosis-proof
    public static final double OCCLUSION_MULTIPLIER_MAX = 3.0;        // cap the upside
    // FIX 4: necrosis is no longer a hard cutoff. A cell that dies becomes a necrotic site with a
    // probability that rises smoothly as O2 falls: 50% at NECROSIS_O2_THRESHOLD, spread over
    // NECROSIS_O2_WIDTH. Both are overridable so the threshold can be sensitivity-tested.
    // Default moved from 0.35 to 0.08: necrosis should happen near anoxia, BELOW the 0.15
    // glycolysis cutoff (0.35 labelled well-oxygenated oxidative cells as necrotic).
    public static double NECROSIS_O2_THRESHOLD = 0.08;
    public static double NECROSIS_O2_WIDTH = 0.02;
    public static double HYPOXIC_DEATH_O2 = 0.06;     // FIX 3b: O2 at which hypoxic death is half-maximal
    public static double HYPOXIC_DEATH_WIDTH = 0.02;
    public static double necrosisProbability(double o2) {
        return 1.0 / (1.0 + Math.exp((o2 - NECROSIS_O2_THRESHOLD) / NECROSIS_O2_WIDTH));
    } // empirically calibrated: observed local O2 at death under PULSED_DRUG (worst-perfused arm) was min 0.28 / avg 0.57 / max 0.76 -- 0.08 was far below the model's actual dynamic range and never triggered
    public static final int PSEUDOPALISADE_RIM_RADIUS_PX = 3;         // ~60um -- a few cell-diameters, matching histologic rim thickness
    public static double PSEUDOPALISADE_MIGRATION_BOOST = 0.3;   // additive probability boost near necrotic/occluded rim
    public static final double PSEUDOPALISADE_CHEMOTAXIS_BOOST = 0.2;  // extra directed-flight bias near the rim
    public static double PSEUDOPALISADE_APOPTOSIS_MULTIPLIER = 2.5; // conservative low-end read of Rong et al.'s 6-20x caspase-3 finding
    public static double PSEUDOPALISADE_QUIESCENCE_SUPPRESSION = 0.3; // reasoned inference (active migratory commitment), not directly measured

    //Vessel creation parameters
    int [] VesselSites;
    int VesselLen;
    int numVesselUnits;
    int [] VesselUnitId; // which individual capillary-like unit each VesselSites[i] belongs to
    int [] vesselUnitAnchor;
    boolean[] vesselOccluded;
    boolean[] isVesselOccludedPixel;
    boolean[] isVessel;
    boolean[] isNecrotic;
    int rimMonitorX, rimMonitorY;


    public static double VEGF_SECRETION_RATE = 0.02;       // VEGF secreted per hypoxia-severity, per cell-step
    public static double VEGF_PRODUCTION_COST_SCALE = 3.0; // ATP cost per unit VEGF secreted this step
    public static double VEGF_CLEARANCE_RATE = 0.05;       // per-substep fractional loss (uptake/degradation)
    public static double VEGF_BENEFIT_STEEPNESS = 8.0;     // sigmoid steepness s
    public static double VEGF_BENEFIT_HALF_POINT = 0.5;    // sigmoid inflection k, in local VEGF concentration
    public static double VEGF_BENEFIT_SCALE = 40.0;        // max payoff bonus at saturating VEGF



    public PDEGrid2D O2;
    Rand rng=new Rand();
    public PDEGrid2D VEGF;
    public PDEGrid2D chemo;


    public Tumor_Model(int xDim, int yDim, TreatmentMode mode){
        super(xDim, yDim, Tumor_Cell.class);
        this.treatmentMode=mode;
        O2=new PDEGrid2D(xDim, yDim);
        VEGF=new PDEGrid2D(xDim, yDim);
        chemo=new PDEGrid2D(xDim, yDim);
        isVessel=new boolean[xDim*yDim];
        isNecrotic=new boolean[xDim*yDim];
        isVesselOccludedPixel=new boolean[xDim*yDim];
        vesselSource = vesselSourceBase;

        double baselineO2 = 0.05;
        for (int i = 0; i < O2.length; i++) {
            O2.Set(i, baselineO2);
        }


    }

    public void equilibrateOxygen(int steps) {
        double currentSource = vesselSource;
        for (int s = 0; s < steps; s++) {
            O2.DiffusionADI(0.5); // same as runtime, not higher
            O2.Update();
            for (int i = 0; i < VesselLen; i++) {
                if (!vesselOccluded[VesselUnitId[i]]) {
                    O2.Set(VesselSites[i], currentSource);
                }
            }
        }
        for (int i = 0; i < VesselLen; i++) {
            if (!vesselOccluded[VesselUnitId[i]]) {
                O2.Set(VesselSites[i], currentSource);
            }
        }
    }


    public void createVessel(int vesselRadius, double sourceValue ){
        //Creates a vessel where O2 diffuses outward from
        int[] hood = Util.CircleHood(true, vesselRadius);
        VesselLen = MapHood(hood, xDim/2, yDim/2);
        VesselSites = Arrays.copyOf(hood, VesselLen);
        for(int i = 0; i < VesselLen; i++){
            int idx = VesselSites[i];
            isVessel[idx] = true;
            O2.Set(idx, sourceValue);
        }

        rimMonitorX = xDim/2 + Math.min(90, xDim/2 - 1);
        rimMonitorY = yDim/2;

    }


    public void createCapillaryBed(int spacingPx, int vesselRadiusPx, double sourceValue, int boundRadiusPx) {
        java.util.List<Integer> sites = new java.util.ArrayList<>();
        java.util.List<Integer> unitIds = new java.util.ArrayList<>();
        java.util.List<Integer> anchors = new java.util.ArrayList<>();
        int clusterSpacingPx = spacingPx * 3;   // coarser grid of cluster centers (glomeruloid tufts)
        int clusterRadiusPx = spacingPx;        // how spread out vessels within one cluster can be
        int vesselsPerCluster = 5;              // tight tuft of several vessels per cluster
        int centerX = xDim / 2, centerY = yDim / 2;
        int nextUnitId=0;

        for (int cx = clusterSpacingPx / 2; cx < xDim; cx += clusterSpacingPx) {
            for (int cy = clusterSpacingPx / 2; cy < yDim; cy += clusterSpacingPx) {
                double dx = cx - centerX, dy = cy - centerY;
                if (dx*dx + dy*dy > (double) boundRadiusPx * boundRadiusPx) continue; // outside the region -- skip

                for (int v = 0; v < vesselsPerCluster; v++) {
                    int x = Math.max(0, Math.min(xDim - 1, cx + rng.Int(2 * clusterRadiusPx + 1) - clusterRadiusPx));
                    int y = Math.max(0, Math.min(yDim - 1, cy + rng.Int(2 * clusterRadiusPx + 1) - clusterRadiusPx));

                    int thisRadius = vesselRadiusPx + rng.Int(2);
                    int[] hood = Util.CircleHood(true, thisRadius);
                    int n = MapHood(hood, x, y);
                    int thisUnitId = nextUnitId++;
                    anchors.add(I(x, y));
                    for (int i = 0; i < n; i++) {
                        sites.add(hood[i]);
                        unitIds.add(thisUnitId);
                        isVessel[hood[i]] = true;
                        O2.Set(hood[i], sourceValue);
                    }
                }            }
        }
        VesselLen = sites.size();
        VesselSites = sites.stream().mapToInt(Integer::intValue).toArray();
        VesselUnitId= unitIds.stream().mapToInt(Integer::intValue).toArray();
        vesselUnitAnchor = anchors.stream().mapToInt(Integer::intValue).toArray();
        numVesselUnits=nextUnitId;
        vesselOccluded=new boolean[nextUnitId];

        rimMonitorX = xDim/2 + Math.min(90, xDim/2 - 1);
        rimMonitorY = yDim/2;
    }
    //Returns {efficiency, leakiness, normalizationBoost} for a vesselIntegrity level


    public boolean hasTumorNearby(int centerIdx, int radiusPx) {
        int cx = ItoX(centerIdx), cy = ItoY(centerIdx);
        int[] hood = Util.CircleHood(true, radiusPx);
        int n = MapHood(hood, cx, cy);
        for (int i = 0; i < n; i++) {
            if (GetAgent(hood[i]) != null) return true;
        }
        return false;
    }

    public boolean nearPseudopalisadeTrigger(int centerIdx, int radiusPx) {
        int cx = ItoX(centerIdx), cy = ItoY(centerIdx);
        int[] hood = Util.CircleHood(true, radiusPx);
        int n = MapHood(hood, cx, cy);
        for (int i = 0; i < n; i++) {
            if (isNecrotic[hood[i]] || isVesselOccludedPixel[hood[i]]) return true;
        }
        return false;
    }

    public double[] computeVesselEfficiencyComponents(double integrity){
        double leakinessRange = Math.max(1e-6, normalizationSweetSpot);
        double leakFrac = Math.min(1.0, Math.max(0.0, (normalizationSweetSpot - integrity) / leakinessRange));
        double leakiness = baselineLeakinessPenalty * leakFrac;

        double delta = (integrity - normalizationSweetSpot) / normalizationWidth;
        double normBoost = normalizationMaxBoost * Math.exp(-delta*delta);

        double efficiency = (1.0 - leakiness) + normBoost;
        return new double[]{efficiency, leakiness, normBoost};
    }

    // FIX 6: the off-period used to scale with drugHalfLife, so a half-life sweep also changed the
    // schedule. It is now the fixed, documented schedule (96 h on / 240 h off).
    public int pulsedOffDuration(){
        return drugOffDuration;
    }


    public static void main(String[] args) {
        if (args.length >= 1 && args[0].equals("--sweep")) {
            runFlexibleSweepPoint(args);
            return;
        }
        if (args.length >= 1 && args[0].equals("--timeseries")) {
            runTimeseriesSweep(args);
            return;
        }
        if (args.length >= 1 && args[0].equals("--chi")) {
            runChiSeries(args);
            return;
        }
        if (args.length >= 1 && args[0].equals("--traits")) {
            runTraitSeries(args);
            return;
        }
        if (args.length >= 1 && args[0].equals("--spatial")) {
            runSpatialSnapshot(args);
            return;
        }
        if(args.length>=2){
            runSweepPoint(args);
            return;
        }

        int x=550; int y=550;
        int totalHours = 6 * 30 * 24; //6 month treatment course

        //3 panel model: untreated, constant drug, pulsed/AT drug
        GridWindow win = new GridWindow("Tumor Model: Untreated, Metronomic (Anti-Angiogenic), Pulsed", x * 3, y, 1);

        Tumor_Model [] models= new Tumor_Model[3];
        models[0]=  new Tumor_Model(x, y, TreatmentMode.NO_DRUG);
        models[1] = new Tumor_Model(x, y, TreatmentMode.METRONOMIC_DRUG);
        models[2] = new Tumor_Model(x, y, TreatmentMode.PULSED_DRUG);

        for (Tumor_Model m : models) {
            //m.createVessel(VESSEL_RADIUS_PX, 1.2);
            m.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, 1.2, 200);
            m.equilibrateOxygen(35);
            m.InitTumor(100, 100);
        }

        UIGrid gifGrid=new UIGrid(x*3, y, 1);
        GifMaker gifMaker = new GifMaker("Tumor_Model.gif", 50, false);

        FileIO outputs=new FileIO("outputs.csv", "w");
        outputs.Write("timestep,model,growGly,growOx,goGly,goOx,totalCells,drugLevel,vesselSource,vesselIntegrity,drugOn,deathsThisTick,growDeaths,goDeaths,cumulativeDeaths,meanTumorO2,rimO2\n");

        //Main run loop
        for(int tick = 0; tick < totalHours; tick++){
            if(tick%models[0].outputIntervalHours==0){
                for (int i = 0; i < models.length; i++) {
                    models[i].modelStep(tick);
                    models[i].DrawModel(win, i);
                    models[i].writeAllOutputs(outputs, tick + 1, i);
                }
                win.TickPause(10);
                for (int i = 0; i < models.length; i++) {
                    models[i].DrawModel(gifGrid, i);
                }
                gifMaker.AddFrame(gifGrid);
            }



        }
        gifMaker.Close();
        outputs.Close();











    }

    static void runSweepPoint(String[] args) {
        double cBaseline   = Double.parseDouble(args[0]);
        double sourceValue = Double.parseDouble(args[1]);
        int ticks = args.length >= 3 ? Integer.parseInt(args[2]) : 500;

        Get_Payoff.c_baseline = cBaseline;

        Tumor_Model model = new Tumor_Model(550, 550, TreatmentMode.NO_DRUG);
        model.rng = new Rand(1000L); // FIX 7: reproducible
        model.vesselSourceBase = sourceValue; // ensures sourceValue persists every tick, not just at init
        model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, sourceValue, 200);
        //model.createVessel(VESSEL_RADIUS_PX, sourceValue);
        model.InitTumor(100, 100);

        for (int tick = 0; tick < ticks; tick++) {
            model.modelStep(tick);
        }

        int[] c = model.lastPopCounts; // growGly, growOx, goGly, goOx
        int growTotal = c[0] + c[1];
        int goTotal   = c[2] + c[3];
        int total = growTotal + goTotal;







        String classification;
        if (total == 0) {
            classification = "EXTINCT";
        } else {
            double growFrac = (double) growTotal / total;
            if (growFrac > 0.55)      classification = "GROW_DOMINANT";
            else if (growFrac < 0.45) classification = "GO_DOMINANT";
            else                      classification = "ROUGHLY_EQUAL";
        }

        System.out.println(cBaseline + "," + sourceValue + "," + growTotal + "," + goTotal + "," + total + "," + classification);
    }



static void runFlexibleSweepPoint(String[] args) {
    TreatmentMode mode = null;
    ChemoSchedule chemoScheduleOverride = ChemoSchedule.CONCURRENT;
    int ticks = 1000;
    int replicate = 0;
    double vesselSourceOverride = 1.2;
    double cBaselineOverride = Get_Payoff.c_baseline;
    java.util.Map<String, Double> instanceOverrides = new java.util.LinkedHashMap<>();
    StringBuilder overrideLabel = new StringBuilder();

    for (int i = 1; i < args.length; i++) {
        String[] kv = args[i].split("=", 2);
        if (kv.length != 2) continue;
        String key = kv[0], valStr = kv[1];

        if (key.equals("mode")) { mode = TreatmentMode.valueOf(valStr); continue; }
        if (key.equals("ticks")) { ticks = Integer.parseInt(valStr); continue; }
        if (key.equals("replicate")) { replicate = Integer.parseInt(valStr); continue; }
        if (key.equals("chemoSchedule")) {
            chemoScheduleOverride = ChemoSchedule.valueOf(valStr);
            overrideLabel.append(key).append("=").append(valStr).append(";");
            continue;
        }

        double value = Double.parseDouble(valStr);
        overrideLabel.append(key).append("=").append(valStr).append(";");
        switch (key) {
            case "cBaseline": cBaselineOverride = value; break;
            case "vesselSourceBase": vesselSourceOverride = value; break;
            case "chemoEC50": CHEMO_EC50 = value; break;
            case "chemoKillMax": CHEMO_KILL_MAX = value; break;
            case "chemoQuiescentResistance": CHEMO_QUIESCENT_RESISTANCE_FACTOR = value; break;
            case "chemoGoResistance": CHEMO_GO_RESISTANCE_FACTOR = value; break;            case "immunePressureMax": IMMUNE_PRESSURE_MAX = value; break;
            case "immuneTamShieldingStrength": IMMUNE_TAM_SHIELDING_STRENGTH = value; break;            case "pseudopalisadeMigrationBoost": PSEUDOPALISADE_MIGRATION_BOOST = value; break;
            case "pseudopalisadeApoptosisMultiplier": PSEUDOPALISADE_APOPTOSIS_MULTIPLIER = value; break;
            case "pseudopalisadeQuiescenceSuppression": PSEUDOPALISADE_QUIESCENCE_SUPPRESSION = value; break;


            case "quiescentStayBoost": QUIESCENT_STAY_BOOST = value; break;

            case "phenotypeSwitchCommitment": PHENOTYPE_SWITCH_COMMITMENT = value; break;
            case "phenotypeSwitchCost": PHENOTYPE_SWITCH_COST = value; break;
            case "payoffSelectionStrength": PAYOFF_SELECTION_STRENGTH = value; break;


            case "occlusionIntegritySensitivity": OCCLUSION_INTEGRITY_SENSITIVITY = value; break;
            case "necrosisThreshold": NECROSIS_O2_THRESHOLD = value; break;
            case "necrosisWidth": NECROSIS_O2_WIDTH = value; break;
            case "phenotypeContinuous": PHENOTYPE_CONTINUOUS = value > 0.5; break;
            case "tradeoffCurvature": TRADEOFF_CURVATURE = value; break;
            case "plasticityRate": PLASTICITY_RATE = value; break;
            case "plasticityNoise": PLASTICITY_NOISE = value; break;
            case "mutationSD": MUTATION_SD = value; break;
            case "initialG": INITIAL_G = value; break;
            case "initialGSD": INITIAL_G_SD = value; break;
            case "moveProbMax": MOVE_PROB_MAX = value; break;
            case "hypoxicDeathO2": HYPOXIC_DEATH_O2 = value; break;
            case "hypoxicDeathWidth": HYPOXIC_DEATH_WIDTH = value; break;
            case "o2ConsumptionScale": O2_CONSUMPTION_SCALE = value; break;
            case "payoffKmO2": Get_Payoff.PAYOFF_KM_O2 = value; break;
            case "oxySigmoidSteepness": Get_Payoff.OXY_SIGMOID_STEEPNESS = value; break;
            case "chemoDosePerEvent":
            case "vesselOcclusionProbPerDay":
            case "adherenceProbability":
            case "chemoWindowCenter":
            case "chemoWindowWidth":
            case "chemoPretreatmentDelay":
            case "drugHalfLife":
            case "drugDosePerTick":
            case "metronomicDoseFraction":
            case "toxicityHolidayDurationHours":
            case "toxicityEventProbPerDay":
            case "normPeakEffect":
            case "normMaxGain":
            case "pruneHalfEffect":
            case "pruneMaxLoss":
            case "pruneHill":
            case "perfusionDrugReduction":
            case "drugOnDuration":
            case "drugOffDuration":
                instanceOverrides.put(key, value);
                break;
            default:
                System.err.println("Unknown sweep parameter, ignored: " + key);
        }
    }
    if (mode == null) {
        System.err.println("Missing required mode=... argument (NO_DRUG, METRONOMIC_DRUG, or PULSED_DRUG)");
        return;
    }

    Get_Payoff.c_baseline = cBaselineOverride;

    Tumor_Model model = new Tumor_Model(550, 550, mode);
    model.rng = new Rand(1000L + replicate); // FIX 7: same replicate number -> identical run
    model.vesselSourceBase = vesselSourceOverride;
    model.chemoSchedule = chemoScheduleOverride;
    for (java.util.Map.Entry<String, Double> e : instanceOverrides.entrySet()) {
        switch (e.getKey()) {
            case "chemoDosePerEvent": model.chemoDosePerEvent = e.getValue(); break;
            case "vesselOcclusionProbPerDay": model.vesselOcclusionProbPerDay = e.getValue(); break;
            case "adherenceProbability": model.adherenceProbability = e.getValue(); break;
            case "chemoWindowCenter": model.chemoWindowCenter = e.getValue(); break;
            case "chemoWindowWidth": model.chemoWindowWidth = e.getValue(); break;
            case "chemoPretreatmentDelay": model.chemoPretreatmentDelay = e.getValue().intValue(); break;
            case "drugDosePerTick": model.drugDosePerTick = e.getValue(); break;
            case "metronomicDoseFraction": model.metronomicDoseFraction = e.getValue(); break;
            case "toxicityHolidayDurationHours": model.toxicityHolidayDurationHours = e.getValue().intValue(); break;
            case "toxicityEventProbPerDay": model.toxicityEventProbPerDay = e.getValue(); break;
            case "normPeakEffect": model.normPeakEffect = e.getValue(); break;
            case "normMaxGain": model.normMaxGain = e.getValue(); break;
            case "pruneHalfEffect": model.pruneHalfEffect = e.getValue(); break;
            case "pruneMaxLoss": model.pruneMaxLoss = e.getValue(); break;
            case "pruneHill": model.pruneHill = e.getValue(); break;
            case "perfusionDrugReduction": model.perfusionDrugReduction = e.getValue(); break;
            case "drugOnDuration": model.drugOnDuration = e.getValue().intValue(); break;
            case "drugOffDuration": model.drugOffDuration = e.getValue().intValue(); break;
            case "drugHalfLife":
                model.drugHalfLife = e.getValue();
                // drugEliminationRate is derived from drugHalfLife at field-init time (using the
                // default 480.0), so it must be recomputed here or a swept drugHalfLife would be
                // silently ignored by the actual elimination math.
                model.drugEliminationRate = Math.log(2.0) / model.drugHalfLife;
                break;
        }
    }

    model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, vesselSourceOverride, 200);
    model.InitTumor(100, 100);

    for (int tick = 0; tick < ticks; tick++) {
        model.modelStep(tick);
    }

    int[] c = model.lastPopCounts;
    int growTotal = c[0] + c[1];
    int goTotal = c[2] + c[3];
    int total = growTotal + goTotal;

    long necroticCount = 0;
    for (boolean b : model.isNecrotic) if (b) necroticCount++;
    double necroticFraction = necroticCount / (double) (model.xDim * model.yDim);

    double avgDeathO2 = model.deathO2Count > 0 ? model.sumDeathO2 / model.deathO2Count : 0.0;
    double reportedMinDeathO2 = model.deathO2Count > 0 ? model.minDeathO2 : 0.0;

    // Rim vs. core composition at the final tick -- checks whether the invasive
    // rim is Go-enriched relative to the core (Gerlee & Nelander 2012 / classic
    // glioma histology), and whether the core is quiescence-enriched (matches
    // hypoxic/pseudopalisading cores in real GBM). Core/rim split is the inner
    // vs. outer half of the tumor's own actual current footprint at this tick
    // -- not the migration-only maxInvasionDistancePx (division spreads cells
    // outward too) and not the whole grid.
    double observedMaxDist = 0.0;
    for (Tumor_Cell cell : model) {
        double dxCenter = cell.Xsq() - model.xDim / 2.0;
        double dyCenter = cell.Ysq() - model.yDim / 2.0;
        double dist = Math.sqrt(dxCenter * dxCenter + dyCenter * dyCenter);
        if (dist > observedMaxDist) observedMaxDist = dist;
    }
    double rimThresholdPx = observedMaxDist / 2.0;

    int growCountCore = 0, goCountCore = 0, quiescCountCore = 0;
    int growCountRim = 0, goCountRim = 0, quiescCountRim = 0;
    for (Tumor_Cell cell : model) {
        double dxCenter = cell.Xsq() - model.xDim / 2.0;
        double dyCenter = cell.Ysq() - model.yDim / 2.0;
        double dist = Math.sqrt(dxCenter * dxCenter + dyCenter * dyCenter);
        boolean inRim = dist >= rimThresholdPx;
        if (cell.quiescent) {
            if (inRim) quiescCountRim++; else quiescCountCore++;
        } else if (cell.type == 1) {
            if (inRim) goCountRim++; else goCountCore++;
        } else {
            if (inRim) growCountRim++; else growCountCore++;
        }
    }

    System.out.println(mode + "," + replicate + "," + overrideLabel + ","
            + growTotal + "," + goTotal + "," + total + "," + model.quiescentCount + ","
            + model.cumulativeDeaths + "," + necroticFraction + "," + model.lastMeanTumorO2 + ","
            + model.chemoLevel + "," + model.vesselIntegrity + ","
            + avgDeathO2 + "," + reportedMinDeathO2 + "," + model.maxDeathO2 + ","
            + model.cumulativePhenotypeSwitches + "," + model.maxInvasionDistancePx + ","
            + growCountCore + "," + goCountCore + "," + quiescCountCore + ","
            + growCountRim + "," + goCountRim + "," + quiescCountRim + ","
            + model.chemoTotalDoseEvents + "," + model.chemoWindowMissedCycles + ","
            + model.totalDoseEvents + "," + model.missedDoseEvents);
    // NOTE: two new trailing columns (totalDoseEvents, missedDoseEvents -- the anti-angiogenic
    // drug's own adherence-driven dose/missed-dose counts, distinct from the chemo-specific
    // chemoTotalDoseEvents/chemoWindowMissedCycles already above) were appended here. Existing
    // CSVs from before this change are unaffected (their own header line still matches their own
    // column count); any NEW run_*.sh script's CSV_HEADER string needs "totalDoseEvents,missedDoseEvents"
    // added at the end to match.
}


    // Shared override-parsing loop for the two new headless dispatch modes below
    // (--timeseries, --spatial). Deliberately a SEPARATE copy of the same key=value parsing
    // logic already in runFlexibleSweepPoint (rather than a shared refactor) so this addition
    // cannot change runFlexibleSweepPoint's existing, already-validated --sweep behavior in any
    // way -- that method is untouched here except for the two purely-additive trailing CSV
    // columns above.
    static class ParsedOverrides {
        TreatmentMode mode = null;
        ChemoSchedule chemoSchedule = ChemoSchedule.CONCURRENT;
        int ticks = -1; // -1 = "not explicitly set"; each caller picks its own default
        int replicate = 0;
        double vesselSourceOverride = 1.2;
        double cBaselineOverride;
        int outputIntervalHoursOverride = -1;
        long[] snapshotTicks = new long[0];
        java.util.Map<String, Double> instanceOverrides = new java.util.LinkedHashMap<>();
        StringBuilder overrideLabel = new StringBuilder();
    }

    static ParsedOverrides parseSharedOverrides(String[] args) {
        ParsedOverrides p = new ParsedOverrides();
        p.cBaselineOverride = Get_Payoff.c_baseline;
        for (int i = 1; i < args.length; i++) {
            String[] kv = args[i].split("=", 2);
            if (kv.length != 2) continue;
            String key = kv[0], valStr = kv[1];

            if (key.equals("mode")) { p.mode = TreatmentMode.valueOf(valStr); continue; }
            if (key.equals("ticks")) { p.ticks = Integer.parseInt(valStr); continue; }
            if (key.equals("replicate")) { p.replicate = Integer.parseInt(valStr); continue; }
            if (key.equals("outputIntervalHours")) { p.outputIntervalHoursOverride = Integer.parseInt(valStr); continue; }
            if (key.equals("snapshotTicks")) {
                String[] parts = valStr.split(",");
                p.snapshotTicks = new long[parts.length];
                for (int j = 0; j < parts.length; j++) p.snapshotTicks[j] = Long.parseLong(parts[j].trim());
                continue;
            }
            if (key.equals("chemoSchedule")) {
                p.chemoSchedule = ChemoSchedule.valueOf(valStr);
                p.overrideLabel.append(key).append("=").append(valStr).append(";");
                continue;
            }

            double value = Double.parseDouble(valStr);
            p.overrideLabel.append(key).append("=").append(valStr).append(";");
            switch (key) {
                case "cBaseline": p.cBaselineOverride = value; break;
                case "vesselSourceBase": p.vesselSourceOverride = value; break;
                case "chemoEC50": CHEMO_EC50 = value; break;
                case "chemoKillMax": CHEMO_KILL_MAX = value; break;
                case "chemoQuiescentResistance": CHEMO_QUIESCENT_RESISTANCE_FACTOR = value; break;
                case "chemoGoResistance": CHEMO_GO_RESISTANCE_FACTOR = value; break;
                case "immunePressureMax": IMMUNE_PRESSURE_MAX = value; break;
                case "immuneTamShieldingStrength": IMMUNE_TAM_SHIELDING_STRENGTH = value; break;
                case "pseudopalisadeMigrationBoost": PSEUDOPALISADE_MIGRATION_BOOST = value; break;
                case "pseudopalisadeApoptosisMultiplier": PSEUDOPALISADE_APOPTOSIS_MULTIPLIER = value; break;
                case "pseudopalisadeQuiescenceSuppression": PSEUDOPALISADE_QUIESCENCE_SUPPRESSION = value; break;
                case "quiescentStayBoost": QUIESCENT_STAY_BOOST = value; break;
                case "phenotypeSwitchCommitment": PHENOTYPE_SWITCH_COMMITMENT = value; break;
                case "phenotypeSwitchCost": PHENOTYPE_SWITCH_COST = value; break;
                case "payoffSelectionStrength": PAYOFF_SELECTION_STRENGTH = value; break;
                case "occlusionIntegritySensitivity": OCCLUSION_INTEGRITY_SENSITIVITY = value; break;
                case "necrosisThreshold": NECROSIS_O2_THRESHOLD = value; break;
                case "necrosisWidth": NECROSIS_O2_WIDTH = value; break;
                case "phenotypeContinuous": PHENOTYPE_CONTINUOUS = value > 0.5; break;
                case "tradeoffCurvature": TRADEOFF_CURVATURE = value; break;
                case "plasticityRate": PLASTICITY_RATE = value; break;
                case "plasticityNoise": PLASTICITY_NOISE = value; break;
                case "mutationSD": MUTATION_SD = value; break;
                case "initialG": INITIAL_G = value; break;
                case "initialGSD": INITIAL_G_SD = value; break;
                case "moveProbMax": MOVE_PROB_MAX = value; break;
                case "hypoxicDeathO2": HYPOXIC_DEATH_O2 = value; break;
                case "hypoxicDeathWidth": HYPOXIC_DEATH_WIDTH = value; break;
                case "o2ConsumptionScale": O2_CONSUMPTION_SCALE = value; break;
                case "payoffKmO2": Get_Payoff.PAYOFF_KM_O2 = value; break;
                case "oxySigmoidSteepness": Get_Payoff.OXY_SIGMOID_STEEPNESS = value; break;
                case "chemoDosePerEvent":
                case "vesselOcclusionProbPerDay":
                case "adherenceProbability":
                case "chemoWindowCenter":
                case "chemoWindowWidth":
                case "chemoPretreatmentDelay":
                case "drugHalfLife":
                case "drugDosePerTick":
                case "metronomicDoseFraction":
                case "toxicityHolidayDurationHours":
                case "toxicityEventProbPerDay":
                case "normPeakEffect":
                case "normMaxGain":
                case "pruneHalfEffect":
                case "pruneMaxLoss":
                case "pruneHill":
                case "perfusionDrugReduction":
                case "drugOnDuration":
                case "drugOffDuration":
                    p.instanceOverrides.put(key, value);
                    break;
                default:
                    System.err.println("Unknown sweep parameter, ignored: " + key);
            }
        }
        return p;
    }

    static void applySharedInstanceOverrides(Tumor_Model model, ParsedOverrides p) {
        for (java.util.Map.Entry<String, Double> e : p.instanceOverrides.entrySet()) {
            switch (e.getKey()) {
                case "chemoDosePerEvent": model.chemoDosePerEvent = e.getValue(); break;
                case "vesselOcclusionProbPerDay": model.vesselOcclusionProbPerDay = e.getValue(); break;
                case "adherenceProbability": model.adherenceProbability = e.getValue(); break;
                case "chemoWindowCenter": model.chemoWindowCenter = e.getValue(); break;
                case "chemoWindowWidth": model.chemoWindowWidth = e.getValue(); break;
                case "chemoPretreatmentDelay": model.chemoPretreatmentDelay = e.getValue().intValue(); break;
                case "drugDosePerTick": model.drugDosePerTick = e.getValue(); break;
                case "metronomicDoseFraction": model.metronomicDoseFraction = e.getValue(); break;
                case "toxicityHolidayDurationHours": model.toxicityHolidayDurationHours = e.getValue().intValue(); break;
                case "toxicityEventProbPerDay": model.toxicityEventProbPerDay = e.getValue(); break;
                case "normPeakEffect": model.normPeakEffect = e.getValue(); break;
                case "normMaxGain": model.normMaxGain = e.getValue(); break;
                case "pruneHalfEffect": model.pruneHalfEffect = e.getValue(); break;
                case "pruneMaxLoss": model.pruneMaxLoss = e.getValue(); break;
                case "pruneHill": model.pruneHill = e.getValue(); break;
                case "perfusionDrugReduction": model.perfusionDrugReduction = e.getValue(); break;
                case "drugOnDuration": model.drugOnDuration = e.getValue().intValue(); break;
                case "drugOffDuration": model.drugOffDuration = e.getValue().intValue(); break;
                case "drugHalfLife":
                    model.drugHalfLife = e.getValue();
                    model.drugEliminationRate = Math.log(2.0) / model.drugHalfLife;
                    break;
            }
        }
    }

    // Emits one row per output interval: tick-level trajectory data for composition/burden,
    // vascular response, drug/chemo delivery, and death-mechanism figures. Purely reads existing
    // model state (nothing here changes simulation behavior) -- every field printed is already
    // computed by modelStep()/writeTimeseriesRow() elsewhere in this class.
    //
    // Usage:
    //   java MyCode.Tumor_Model --timeseries mode=PULSED_DRUG ticks=4320 replicate=0 \
    //        vesselSourceBase=0.85 chemoGoResistance=1.0 outputIntervalHours=24
    //
    // Prints one CSV row per line to stdout (no header -- the calling shell script supplies one):
    //   mode,replicate,overrideLabel,tick,growGly,growOx,goGly,goOx,total,quiescentCount,
    //   drugLevel,chemoLevel,vesselSource,vesselIntegrity,vesselEfficiency,leakiness,normBoost,
    //   scheduledDrugOn,actuallyDosed,deathsThisTick,growDeathsThisTick,goDeathsThisTick,
    //   cumulativeDeaths,cumulativePhenotypeSwitches,lastMeanTumorO2,rimO2,
    //   chemoTotalDoseEvents,chemoWindowMissedCycles
    static void runTimeseriesSweep(String[] args) {
        ParsedOverrides p = parseSharedOverrides(args);
        if (p.mode == null) {
            System.err.println("Missing required mode=... argument (NO_DRUG, METRONOMIC_DRUG, or PULSED_DRUG)");
            return;
        }
        int ticks = p.ticks > 0 ? p.ticks : 4320; // default 180 days
        int outputIntervalHours = p.outputIntervalHoursOverride > 0 ? p.outputIntervalHoursOverride : 24;

        Get_Payoff.c_baseline = p.cBaselineOverride;
        Tumor_Model model = new Tumor_Model(550, 550, p.mode);
        model.rng = new Rand(1000L + p.replicate); // FIX 7: same replicate number -> identical run
        model.vesselSourceBase = p.vesselSourceOverride;
        model.chemoSchedule = p.chemoSchedule;
        applySharedInstanceOverrides(model, p);

        model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, p.vesselSourceOverride, 200);
        model.InitTumor(100, 100);

        String prefix = p.mode + "," + p.replicate + "," + p.overrideLabel;

        for (int tick = 0; tick < ticks; tick++) {
            model.modelStep(tick);
            if (tick % outputIntervalHours == 0) {
                boolean scheduledDrugOn = false;
                if (p.mode == TreatmentMode.PULSED_DRUG) {
                    int cycleLength = model.drugOnDuration + model.pulsedOffDuration();
                    int phase = tick % cycleLength;
                    scheduledDrugOn = phase < model.drugOnDuration;
                }
                int[] count = model.lastPopCounts;
                int total = count[0] + count[1] + count[2] + count[3];
                double rimO2 = model.lastRimO2;
                double[] vesselComponents = model.computeVesselEfficiencyComponents(model.vesselIntegrity);

                System.out.println(prefix + "," + tick + "," +
                        count[0] + "," + count[1] + "," + count[2] + "," + count[3] + "," + total + "," +
                        model.quiescentCount + "," +
                        model.drugLevel + "," + model.chemoLevel + "," +
                        model.vesselSource + "," + model.vesselIntegrity + "," +
                        vesselComponents[0] + "," + vesselComponents[1] + "," + vesselComponents[2] + "," +
                        (scheduledDrugOn ? 1 : 0) + "," + (model.lastDrugOn ? 1 : 0) + "," +
                        model.deathsThisTick + "," + model.growDeathsThisTick + "," + model.goDeathsThisTick + "," +
                        model.cumulativeDeaths + "," + model.cumulativePhenotypeSwitches + "," +
                        model.lastMeanTumorO2 + "," + rimO2 + "," +
                        model.chemoTotalDoseEvents + "," + model.chemoWindowMissedCycles);
            }
        }
    }

    // CHI output (Sadhukhan et al. 2026 discriminator chi = c / (2 sqrt(r D))). One row per day:
    //   mode,replicate,overrideLabel,tick,total,goCells,r50,r95,r99,rmax,
    //   then for band b in {outer 10%, outer 20%}: cellDays,moves,moveSqSum,divisions
    // Radii are in lattice sites (1 site = 20 um); counters cover the cell step on that day only.
    static void runChiSeries(String[] args) {
        ParsedOverrides p = parseSharedOverrides(args);
        if (p.mode == null) { System.err.println("Missing mode=..."); return; }
        int ticks = p.ticks > 0 ? p.ticks : 4320;
        Get_Payoff.c_baseline = p.cBaselineOverride;
        Tumor_Model model = new Tumor_Model(550, 550, p.mode);
        model.rng = new Rand(1000L + p.replicate);
        model.vesselSourceBase = p.vesselSourceOverride;
        model.chemoSchedule = p.chemoSchedule;
        applySharedInstanceOverrides(model, p);
        model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, p.vesselSourceOverride, 200);
        model.InitTumor(100, 100);
        String prefix = p.mode + "," + p.replicate + "," + p.overrideLabel;
        for (int tick = 0; tick < ticks; tick++) {
            model.modelStep(tick);
            if (tick % model.cellStepIntervalHours != 0) continue;
            int n = 0, go = 0;
            for (Tumor_Cell c : model) { n++; if (c.type == 1) go++; }
            double[] r = new double[n];
            int i = 0;
            for (Tumor_Cell c : model) {
                double dx = c.Xsq() - model.xDim / 2.0, dy = c.Ysq() - model.yDim / 2.0;
                r[i++] = Math.sqrt(dx * dx + dy * dy);
            }
            java.util.Arrays.sort(r);
            StringBuilder sb = new StringBuilder(prefix).append(',').append(tick).append(',').append(n).append(',').append(go);
            for (double q : new double[]{0.50, 0.95, 0.99}) sb.append(',').append(n > 0 ? r[Math.min(n - 1, (int) (q * n))] : 0);
            sb.append(',').append(n > 0 ? r[n - 1] : 0);
            for (int b = 0; b < 2; b++) {
                sb.append(',').append(model.chiCellDays[b]).append(',').append(model.chiMoves[b])
                  .append(',').append(model.chiMoveSq[b]).append(',').append(model.chiDivs[b]);
                model.chiCellDays[b] = 0; model.chiMoves[b] = 0; model.chiMoveSq[b] = 0; model.chiDivs[b] = 0;
            }
            System.out.println(sb);
        }
    }

    // PHENOTYPIC SPECTRUM output: one row per output interval with the distribution of the go-grow
    // trait g. Forces PHENOTYPE_CONTINUOUS on.
    // Usage: java MyCode.Tumor_Model --traits mode=NO_DRUG ticks=4320 replicate=0 tradeoffCurvature=-100
    // Columns: mode,replicate,overrideLabel,tick,total,meanG,sdG,meanGcore,meanGrim,meanO2,bin0..bin19
    //   (bin k counts cells with k/20 <= g < (k+1)/20; core = inner half of the radius, rim = outer 20%)
    static void runTraitSeries(String[] args) {
        ParsedOverrides p = parseSharedOverrides(args);
        if (p.mode == null) {
            System.err.println("Missing required mode=... argument (NO_DRUG, METRONOMIC_DRUG, or PULSED_DRUG)");
            return;
        }
        PHENOTYPE_CONTINUOUS = true;
        int ticks = p.ticks > 0 ? p.ticks : 4320;
        int outputIntervalHours = p.outputIntervalHoursOverride > 0 ? p.outputIntervalHoursOverride : 24;
        Get_Payoff.c_baseline = p.cBaselineOverride;
        Tumor_Model model = new Tumor_Model(550, 550, p.mode);
        model.rng = new Rand(1000L + p.replicate);
        model.vesselSourceBase = p.vesselSourceOverride;
        model.chemoSchedule = p.chemoSchedule;
        applySharedInstanceOverrides(model, p);
        model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, p.vesselSourceOverride, 200);
        model.InitTumor(100, 100);
        String prefix = p.mode + "," + p.replicate + "," + p.overrideLabel;
        for (int tick = 0; tick < ticks; tick++) {
            model.modelStep(tick);
            if (tick % outputIntervalHours != 0) continue;
            int[] bins = new int[20];
            double sum = 0, sum2 = 0, maxR2 = 0;
            int n = 0;
            for (Tumor_Cell c : model) {
                double dx = c.Xsq() - model.xDim / 2.0, dy = c.Ysq() - model.yDim / 2.0;
                maxR2 = Math.max(maxR2, dx * dx + dy * dy);
                bins[Math.min(19, (int) (c.g * 20))]++;
                sum += c.g; sum2 += c.g * c.g; n++;
            }
            double coreSum = 0, rimSum = 0; int coreN = 0, rimN = 0;
            for (Tumor_Cell c : model) {
                double dx = c.Xsq() - model.xDim / 2.0, dy = c.Ysq() - model.yDim / 2.0;
                double r2 = dx * dx + dy * dy;
                if (r2 <= 0.25 * maxR2) { coreSum += c.g; coreN++; }
                if (r2 >= 0.64 * maxR2) { rimSum += c.g; rimN++; }
            }
            double mean = n > 0 ? sum / n : 0;
            double sd = n > 1 ? Math.sqrt(Math.max(0, sum2 / n - mean * mean)) : 0;
            StringBuilder sb = new StringBuilder();
            sb.append(prefix).append(',').append(tick).append(',').append(n).append(',')
              .append(mean).append(',').append(sd).append(',')
              .append(coreN > 0 ? coreSum / coreN : 0).append(',').append(rimN > 0 ? rimSum / rimN : 0).append(',')
              .append(model.lastMeanTumorO2);
            for (int b : bins) sb.append(',').append(b);
            System.out.println(sb);
        }
    }

    // Dumps per-cell spatial state (position, phenotype, quiescence, local O2) plus vessel sites
    // at the requested snapshot ticks, for spatial-morphology figures. Snapshot ticks should be
    // multiples of cellStepIntervalHours (24) -- cell-level state (type/quiescent/position) only
    // updates on those ticks; other ticks would just re-dump the previous cell-step's positions.
    //
    // Usage:
    //   java MyCode.Tumor_Model --spatial mode=PULSED_DRUG replicate=0 vesselSourceBase=0.85 \
    //        snapshotTicks=0,2160,4320
    //
    // Prints one CSV row per grid site to stdout (no header):
    //   mode,replicate,overrideLabel,tick,x,y,type,quiescent,localO2,isVessel
    //   (x,y are centered on the tumor's origin, i.e. raw grid coord minus xDim/2 or yDim/2;
    //    type=-1 for vessel rows; quiescent/isVessel are 0 or 1)
    static void runSpatialSnapshot(String[] args) {
        ParsedOverrides p = parseSharedOverrides(args);
        if (p.mode == null) {
            System.err.println("Missing required mode=... argument (NO_DRUG, METRONOMIC_DRUG, or PULSED_DRUG)");
            return;
        }
        if (p.snapshotTicks.length == 0) {
            System.err.println("Missing required snapshotTicks=... argument (comma-separated tick list, e.g. 0,2160,4320)");
            return;
        }
        long maxSnapshotTick = 0;
        for (long t : p.snapshotTicks) maxSnapshotTick = Math.max(maxSnapshotTick, t);
        int ticks = p.ticks > 0 ? p.ticks : (int) maxSnapshotTick + 1;

        Get_Payoff.c_baseline = p.cBaselineOverride;
        Tumor_Model model = new Tumor_Model(550, 550, p.mode);
        model.rng = new Rand(1000L + p.replicate); // FIX 7: same replicate number -> identical run
        model.vesselSourceBase = p.vesselSourceOverride;
        model.chemoSchedule = p.chemoSchedule;
        applySharedInstanceOverrides(model, p);

        model.createCapillaryBed(CAPILLARY_SPACING_PX, VESSEL_RADIUS_PX, p.vesselSourceOverride, 200);
        model.InitTumor(100, 100);

        String prefix = p.mode + "," + p.replicate + "," + p.overrideLabel;
        java.util.Set<Long> wanted = new java.util.HashSet<>();
        for (long t : p.snapshotTicks) wanted.add(t);

        for (int tick = 0; tick < ticks; tick++) {
            model.modelStep(tick);
            if (wanted.contains((long) tick)) {
                double cx = model.xDim / 2.0, cy = model.yDim / 2.0;
                for (Tumor_Cell cell : model) {
                    double localO2 = model.O2.Get(cell.Xsq(), cell.Ysq());
                    System.out.println(prefix + "," + tick + "," +
                            (int) (cell.Xsq() - cx) + "," + (int) (cell.Ysq() - cy) + "," +
                            cell.type + "," + (cell.quiescent ? 1 : 0) + "," + localO2 + "," + 0 + "," +
                            (PHENOTYPE_CONTINUOUS ? cell.g : (double) cell.type));
                }
                for (int i = 0; i < model.VesselLen; i++) {
                    int idx = model.VesselSites[i];
                    int vx = model.ItoX(idx), vy = model.ItoY(idx);
                    double localO2 = model.O2.Get(idx);
                    System.out.println(prefix + "," + tick + "," +
                            (int) (vx - cx) + "," + (int) (vy - cy) + "," +
                            -1 + "," + 0 + "," + localO2 + "," + 1 + "," + -1);
                }
            }
        }
    }

    public void InitTumor(double radius, double localATP){
        int[] tumor = Util.CircleHood(true, radius);
        int len = MapHood(tumor, xDim / 2, yDim / 2);


        for (int i = 0; i < len; i++) {
            int idx = tumor[i];
            if (GetAgent(idx) == null && !isVessel[idx]) {
                int x = ItoX(idx);
                int y = ItoY(idx);
                double localO2 = O2.Get(x, y);


                double[] probs = getGoGrowProb(localO2, localATP, 0.0, 0.0);
                double goProb = probs[1];


                Tumor_Cell c = NewAgentSQ(idx);
                c.ATP_tally = 10;


                if (rng.Double() < goProb) {
                    c.type = 1;
                } else {
                    c.type = 0;


                }
                if (PHENOTYPE_CONTINUOUS) {
                    c.g = clamp01(rng.Gaussian(INITIAL_G, INITIAL_G_SD));
                    c.type = c.g >= 0.5 ? 1 : 0;
                }
            }
        }
    }

    public void resetTreatmentState() {
        scheduledDrugOnPrev = false;
        lastDrugOn = false;
        drugLevel = 0.0;
        cumulativeDeaths = 0;
        cumulativeDrugExposure = 0.0;
        cumulativeScheduledDose = 0.0;
        cumulativeDeliveredDose = 0.0;
        toxicityHolidayTicksLeft = 0;
        currentCourseAdhered = true;
        totalDoseEvents = 0;
        missedDoseEvents = 0;
        deathsThisTick = 0;
        growDeathsThisTick = 0;
        goDeathsThisTick = 0;
        growOxDeathsThisTick = 0;
        growGlyDeathsThisTick = 0;
        goOxDeathsThisTick = 0;
        goGlyDeathsThisTick = 0;
        chemoLevel = 0.0;
        chemoCourseAdhered = true;
        chemoTotalDoseEvents = 0;
        chemoMissedDoseEvents = 0;
        chemoWindowMissedCycles = 0;
    }

    public void DrawModel(UIGrid win, int iModel) {
        int xOffset=iModel*xDim;

        for (int x = 0; x < xDim; x++) {
            for (int y = 0; y < yDim; y++) {
                double localO2=O2.Get(x, y);
                int idx = I(x, y);
                Tumor_Cell drawMe = GetAgent(x, y);
                int drawX = xOffset + x;
                int drawY = y;
                if (isVessel[idx]) {
                    if (isVesselOccludedPixel[idx]) {
                        win.SetPix(drawX, drawY, RGB256(20, 20, 20)); // thrombosed, no longer functional
                    } else {
                        double integrityColor = vesselIntegrity;
                        int red = (int)(255 * integrityColor);
                        red = Math.max(50, Math.min(255, red));
                        win.SetPix(drawX, drawY, RGB256(red, 0, 0));
                    }
                } else if (drawMe != null) {
                    if (drawMe.type == 1) {
                        if(localO2<0.15){
                            win.SetPix(drawX, drawY, RGB256(102, 102, 255));
                        }
                        else{
                            win.SetPix(drawX, drawY, RGB256(153, 51, 255));
                        }
                    } else {
                        if(localO2<0.15){
                            win.SetPix(drawX, drawY, RGB256(153, 153, 255));
                        }
                        else{
                            win.SetPix(drawX, drawY, RGB256(255, 102, 178));
                        }
                    }
                } else if (isNecrotic[idx]) {
                    win.SetPix(drawX, drawY, RGB256(40, 40, 40));
                } else {
                    win.SetPix(drawX, drawY, RGB(1, 1, 1));
                }
            }
        }
    }

    public static final double ATP_SCALE = 300.0;
    public static final double localInfluence=0.75;
    public static final double chemotaxisBias=0.6;
    public static final double quiescWeightMax = 1.0;
    public static final double quiescentDeathProtection = 0.4;


    public double[] getGoGrowProb(double O2, double ATP, double localGlyFraction, double crowdPenalty) {
        double o = Get_Payoff.oxyScore(O2);
        double h=Get_Payoff.hypScore(O2);
        double a = Get_Payoff.clamp01(ATP / ATP_SCALE);






        double growWeight = 1 + o + a;
        double goWeight   = 1 +(2*h) + (1 - a)+(localInfluence * localGlyFraction);
        double quiescWeight=quiescWeightMax*((1-a)+2*crowdPenalty+2*h);


        double sum = growWeight + goWeight;
        double realSum=growWeight + goWeight+quiescWeight;
        return new double[]{growWeight / sum, goWeight / sum, quiescWeight/realSum};
    }

    //Tracks all deaths in the tumor
    int deathsThisTick = 0;
    int growDeathsThisTick = 0;
    int goDeathsThisTick = 0;
    int growOxDeathsThisTick = 0;
    int growGlyDeathsThisTick = 0;
    int goOxDeathsThisTick = 0;
    int goGlyDeathsThisTick = 0;

    int quiescentCount = 0;
    long cumulativeDeaths = 0;
    long cumulativePhenotypeSwitches = 0;   // total committed Go<->Grow switches across the whole run
    double maxInvasionDistancePx = 0.0;     // furthest any cell has ever migrated from the tumor's origin (xDim/2, yDim/2); 1px = 20um

    double lastMeanTumorO2 = 0.0;
    double lastRimO2 = 0.0;
    // CHI measurement (--chi mode): leading-edge bands. Index 0 = outer 10% of the radius, 1 = outer 20%.
    public double[] chiBandR2 = new double[]{Double.MAX_VALUE, Double.MAX_VALUE};
    public long[] chiCellDays = new long[2], chiMoves = new long[2], chiDivs = new long[2];
    public double[] chiMoveSq = new double[2];

    double sumDeathO2 = 0.0;
    double minDeathO2 = Double.MAX_VALUE;
    double maxDeathO2 = 0.0;
    long deathO2Count = 0;

    public void recordDeath(int cellType, boolean isGly){
        deathsThisTick++;
        cumulativeDeaths++;
        if(cellType == 0){
            growDeathsThisTick++;
            if(isGly) growGlyDeathsThisTick++; else growOxDeathsThisTick++;
        } else {
            goDeathsThisTick++;
            if(isGly) goGlyDeathsThisTick++; else goOxDeathsThisTick++;
        }
    }

    //Returns tumor composition
    public int[] countAllPops(){
        int growOx=0, growGly=0;
        int goOx=0, goGly=0;
        for(Tumor_Cell cell: this){
            double localO2 = O2.Get(cell.Xsq(), cell.Ysq());
            boolean isGly = localO2 < 0.15;
            if(cell.type == 0){
                if(isGly){
                    growGly++;
                } else {
                    growOx++;
                }
            } else {
                if(isGly){
                    goGly++;
                } else {
                    goOx++;
                }
            }
        }
        return new int[]{growGly, growOx, goGly, goOx};
    }


    public void writeAllOutputs(FileIO populations, int timesteps, int iModel) {
        writeTimeseriesRow(populations, timesteps, iModel);
    }

    // Shared per-tick row writer -- includes the ox/gly death split and quiescent-count columns
    // (added alongside the grow/go death split and raw death/cell counts already tracked above).
    public void writeTimeseriesRow(FileIO out, int timesteps, int iModel) {
        boolean scheduledDrugOn = false;
        if (treatmentMode == TreatmentMode.PULSED_DRUG) {
            int cycleLength = drugOnDuration + pulsedOffDuration();
            int phase = timesteps % cycleLength;
            scheduledDrugOn = phase < drugOnDuration;
        }

        int[] count=lastPopCounts;
        int total = count[0]+count[1]+count[2]+count[3];
        double rimO2 = lastRimO2;

        // Compute vessel efficiency components
        double[] vesselComponents = computeVesselEfficiencyComponents(vesselIntegrity);
        double vesselEfficiency = vesselComponents[0];
        double leakiness = vesselComponents[1];
        double normBoost = vesselComponents[2];

        out.Write(timesteps + "," + iModel + "," + count[0] + "," + count[1] + ","
                + count[2] + "," + count[3] + "," + total + "," + drugLevel + ","
                + vesselSource + "," + vesselIntegrity + "," + vesselEfficiency + ","
                + leakiness + "," + normBoost + "," + (scheduledDrugOn ? 1 : 0) + ","
                + (lastDrugOn ? 1 : 0) + ","
                + deathsThisTick + "," + growDeathsThisTick + "," + goDeathsThisTick + ","
                + growOxDeathsThisTick + "," + growGlyDeathsThisTick + "," + goOxDeathsThisTick + "," + goGlyDeathsThisTick + ","
                + quiescentCount + "," + cumulativeDeaths + "," + lastMeanTumorO2 + "," + rimO2 + "\n");
    }

    int [] lastPopCounts=new int[]{0,0,0,0};


    public void modelStep(int tick) {

        boolean scheduledDrugOn = false;

        if (treatmentMode == TreatmentMode.PULSED_DRUG) {
            int cycleLength = drugOnDuration + pulsedOffDuration();
            int phase = tick % cycleLength;
            scheduledDrugOn = phase < drugOnDuration;
        }
        boolean drugOn = false;

        if (treatmentMode == TreatmentMode.NO_DRUG) {
            drugOn = false;
        } else if (treatmentMode == TreatmentMode.METRONOMIC_DRUG) {
            drugOn = true;
        } else if (treatmentMode == TreatmentMode.PULSED_DRUG) {
            int cycleLength = drugOnDuration + pulsedOffDuration();
            int phase = tick % cycleLength;
            drugOn = phase < drugOnDuration;
        }

        boolean courseJustStarted = (treatmentMode == TreatmentMode.METRONOMIC_DRUG)
                ? (tick % metronomicCourseDurationHours == 0)
                : (drugOn && !scheduledDrugOnPrev);
        scheduledDrugOnPrev = drugOn;
        if(courseJustStarted){
            currentCourseAdhered = rng.Double() < adherenceProbability;
            totalDoseEvents++;
            if(!currentCourseAdhered) missedDoseEvents++;
        }
        boolean actuallyDosed = drugOn && currentCourseAdhered;

        if (treatmentMode != TreatmentMode.NO_DRUG && tick % 24 == 0
                && toxicityHolidayTicksLeft <= 0 && cumulativeDeliveredDose > 0
                && rng.Double() < toxicityEventProbPerDay) {
            toxicityHolidayTicksLeft = toxicityHolidayDurationHours;
        }

        if(toxicityHolidayTicksLeft > 0){
            actuallyDosed = false;
            toxicityHolidayTicksLeft--;
            if(toxicityHolidayTicksLeft==0) cumulativeDrugExposure = 0.0;
        }

        lastDrugOn = actuallyDosed;

        // Chemo (irinotecan/SN-38) -- independent q2week dosing, combo regime alongside the anti-angiogenic drug above.
        // chemoSchedule controls WHEN a q2week checkpoint actually delivers a dose;
        // CONCURRENT (the default) reproduces the original always-dose-on-schedule
        // behavior exactly, so existing results are unaffected unless chemoSchedule is
        // explicitly overridden.
        if (treatmentMode != TreatmentMode.NO_DRUG) {
            boolean checkpointDue;
            switch (chemoSchedule) {
                case DELAYED_FIXED:
                    checkpointDue = tick >= chemoPretreatmentDelay
                            && (tick - chemoPretreatmentDelay) % CHEMO_CYCLE_LENGTH_HOURS == 0;
                    break;
                case WINDOW_TIMED:
                case CONCURRENT:
                default:
                    checkpointDue = tick % CHEMO_CYCLE_LENGTH_HOURS == 0;
            }
            if (checkpointDue) {
                boolean inNormalizationWindow = chemoSchedule != ChemoSchedule.WINDOW_TIMED
                        || (vesselIntegrity >= chemoWindowCenter - chemoWindowWidth
                            && vesselIntegrity <= chemoWindowCenter + chemoWindowWidth);
                if (inNormalizationWindow) {
                    chemoCourseAdhered = rng.Double() < adherenceProbability;
                    chemoTotalDoseEvents++;
                    if (!chemoCourseAdhered) chemoMissedDoseEvents++;
                    if (chemoCourseAdhered) {
                        chemoLevel += chemoDosePerEvent;
                    }
                } else {
                    chemoWindowMissedCycles++;
                }
            }
            chemoLevel *= Math.exp(-CHEMO_ELIMINATION_RATE);
            if (chemoLevel < 1e-6) chemoLevel = 0.0;
        }

        if(treatmentMode==TreatmentMode.NO_DRUG){
            drugLevel = 0.0;
        }else{
            double nominalDose = (treatmentMode == TreatmentMode.METRONOMIC_DRUG)
                    ? metronomicDosePerTick()
                    : drugDosePerTick;
            if (drugOn) {
                cumulativeScheduledDose += nominalDose;
            }
            if (actuallyDosed) {
                drugLevel += nominalDose;
                cumulativeDrugExposure += nominalDose;
                cumulativeDeliveredDose += nominalDose;

            }
            drugLevel *= Math.exp(-drugEliminationRate);
            if (drugLevel < 1e-6) drugLevel = 0.0;
        }

        if (tick % cellStepIntervalHours != 0) {
            return;
        }

        deathsThisTick = 0;
        growDeathsThisTick = 0;
        goDeathsThisTick = 0;
        growOxDeathsThisTick = 0;
        growGlyDeathsThisTick = 0;
        goOxDeathsThisTick = 0;
        goGlyDeathsThisTick = 0;

        double occlusionMultiplier = Math.max(OCCLUSION_MULTIPLIER_MIN, Math.min(OCCLUSION_MULTIPLIER_MAX,
                1.0 + OCCLUSION_INTEGRITY_SENSITIVITY * (OCCLUSION_INTEGRITY_REFERENCE - vesselIntegrity)));
        double effectiveOcclusionProb = vesselOcclusionProbPerDay * occlusionMultiplier;

        int tumorProximityRadiusPx = CAPILLARY_SPACING_PX * 3; // roughly one cluster-spacing of surrounding tissue
        for (int u = 0; u < numVesselUnits; u++) {
            if (vesselOccluded[u]) continue;
            if (hasTumorNearby(vesselUnitAnchor[u], tumorProximityRadiusPx) && rng.Double() < effectiveOcclusionProb) {
                vesselOccluded[u] = true;
                for (int i = 0; i < VesselLen; i++) {
                    if (VesselUnitId[i] == u) isVesselOccludedPixel[VesselSites[i]] = true;
                }
            }
        }

        double drugEffect = maxVesselReduction * (drugLevel / (drugLevel + drugEC50));

        // FIX 1: ONE vessel-response law for every arm, driven only by the drug effect E (0..max).
        // Previously each TreatmentMode had its own hard-coded target and perfusion, so "metronomic
        // normalises, pulsed prunes" was an input. Now it can only emerge from the drug levels each
        // schedule produces (Jain's normalisation window: moderate anti-angiogenic effect normalises
        // vessels, strong effect prunes them). With no drug, E = 0 and this reduces exactly to the
        // old untreated behaviour.
        double targetIntegrity = vesselTargetIntegrity(drugEffect);
        double rateScale = 0.3 + 1.2 * (drugEffect / maxVesselReduction); // drug speeds remodelling; 0.3 = old untreated drift
        double rate = vesselRemodelRate * rateScale
                * (targetIntegrity > vesselIntegrity ? vesselRegrowthRateMultiplier : 1.0);

        vesselIntegrity += (targetIntegrity - vesselIntegrity) * rate;
        vesselIntegrity = Math.max(0.0, Math.min(1.0, vesselIntegrity));

        double perfusionMultiplier = untreatedPerfusionMultiplier
                * Math.max(perfusionFloor, 1.0 - perfusionDrugReduction * drugEffect);

        double vesselEfficiency = computeVesselEfficiencyComponents(vesselIntegrity)[0];
        vesselSource = vesselSourceBase * vesselIntegrity * perfusionMultiplier * vesselEfficiency;
        double currentSource = vesselSource;
        double currentChemoSource = chemoLevel * vesselIntegrity * perfusionMultiplier * vesselEfficiency;


        int substeps = 25;
        double subRate = 0.5;
        for (int s = 0; s < substeps; s++) {
            O2.DiffusionADI(subRate);
            O2.Update();
            for (int i = 0; i < VesselLen; i++) {
                if (!vesselOccluded[VesselUnitId[i]]) {
                    O2.Set(VesselSites[i], currentSource);
                }
            }

            VEGF.DiffusionADI(subRate);
            VEGF.Update();
            for (int i = 0; i < VEGF.length; i++) {
                double v = VEGF.Get(i);
                if (v > 0) VEGF.Set(i, v * (1.0 - VEGF_CLEARANCE_RATE));
            }

            chemo.DiffusionADI(subRate);
            chemo.Update();
            for (int i = 0; i < chemo.length; i++) {
                double c = chemo.Get(i);
                if (c > 0) chemo.Set(i, c * (1.0 - CHEMO_TISSUE_CLEARANCE_RATE));
            }
            for (int i = 0; i < VesselLen; i++) {
                if (!vesselOccluded[VesselUnitId[i]]) {
                    chemo.Set(VesselSites[i], currentChemoSource);
                }
            }

            for (Tumor_Cell cell : this) {
                int cx = cell.Xsq(), cy = cell.Ysq();
                double o2 = O2.Get(cx, cy);

                double vegfSecretion = (VEGF_SECRETION_RATE * Get_Payoff.hypScore(o2)) / substeps;
                VEGF.Add(cx, cy, vegfSecretion);

                if (cell.quiescent) continue;
                double vmax = PHENOTYPE_CONTINUOUS
                        ? VMAX_GROW * (1 - cell.g) + VMAX_GO * cell.g
                        : ((cell.type == 0) ? VMAX_GROW : VMAX_GO);
                double consumption = (O2_CONSUMPTION_SCALE * vmax / substeps) * (o2 / (o2 + KM_O2));
                O2.Add(cx, cy, -consumption);
                if (O2.Get(cx, cy) < 0.0) O2.Set(cx, cy, 0.0);
            }
        }
        // Reinforce vessel boundary condition after diffusion
        for (int i = 0; i < VesselLen; i++) {
            if (!vesselOccluded[VesselUnitId[i]]) {
                O2.Set(VesselSites[i], currentSource);
                chemo.Set(VesselSites[i], currentChemoSource);

            }
        }


        double o2Sum = 0.0;
        int o2SampleCount = 0;
        for (Tumor_Cell cell : this) {
            double o2 = O2.Get(cell.Xsq(), cell.Ysq());
            o2Sum += o2;
            o2SampleCount++;
        }
        lastMeanTumorO2 = o2SampleCount > 0 ? o2Sum / o2SampleCount : 0.0;
        // FIX 7: rim O2 used to be one fixed grid point 90 px from centre. It is now the mean O2 of
        // cells in the outer 20% of the tumour's current radius.
        double maxR2 = 0.0;
        for (Tumor_Cell cell : this) {
            double dx = cell.Xsq() - xDim / 2.0, dy = cell.Ysq() - yDim / 2.0;
            maxR2 = Math.max(maxR2, dx * dx + dy * dy);
        }
        double rimR2 = 0.64 * maxR2; // (0.8 r)^2
        double rimSum = 0.0; int rimN = 0;
        for (Tumor_Cell cell : this) {
            double dx = cell.Xsq() - xDim / 2.0, dy = cell.Ysq() - yDim / 2.0;
            if (dx * dx + dy * dy >= rimR2) { rimSum += O2.Get(cell.Xsq(), cell.Ysq()); rimN++; }
        }
        lastRimO2 = rimN > 0 ? rimSum / rimN : 0.0;
        chiBandR2[0] = 0.81 * maxR2;   // (0.9 r)^2
        chiBandR2[1] = 0.64 * maxR2;   // (0.8 r)^2


        for (Tumor_Cell cell : this) {
            cell.Step(tick);
        }

        int qCount = 0;
        for (Tumor_Cell cell : this) {
            if (cell.quiescent) qCount++;
        }
        quiescentCount = qCount;

        lastPopCounts = countAllPops();
    }

}


class Tumor_Cell extends AgentSQ2Dunstackable<Tumor_Model> {


    public int type;
    public double g = 0.0;   // continuous go-grow trait (only used when PHENOTYPE_CONTINUOUS)
    public double ATP_tally = 0;
    int switch_count = 0;
    public boolean quiescent;






    public void Step(int tick) {

        if(!IsAlive()){
            Dispose();
        }


        double localO2 = G.O2.Get(Xsq(), Ysq());
        int selfIdx = G.I(Xsq(), Ysq());
        final double chiDx0 = Xsq() - G.xDim / 2.0, chiDy0 = Ysq() - G.yDim / 2.0;
        final double chiR2 = chiDx0 * chiDx0 + chiDy0 * chiDy0;
        for (int b = 0; b < 2; b++) if (chiR2 >= G.chiBandR2[b]) G.chiCellDays[b]++;
        boolean nearPseudopalisadeRim = G.nearPseudopalisadeTrigger(selfIdx, Tumor_Model.PSEUDOPALISADE_RIM_RADIUS_PX);
        int[] hood = Util.MooreHood(false);
        int n1 = G.MapHood(hood, Xsq(), Ysq());
        double payoff;
        int occupiedNeighbors = 0;


        for (int i = 0; i < n1; i++) {
            if (G.GetAgent(hood[i]) != null) {
                occupiedNeighbors++;
            }
        }
        double crowdPenalty = (double) occupiedNeighbors / n1;

        //Determine neighborhood composition
        int goCount = 0;
        int growCount = 0;
        double goSum = 0.0, growSum = 0.0;   // continuous mode: neighbours contribute g and 1-g
        int emptyCount = 0;
        int glyNeighborCount = 0;
        int oxNeighborCount = 0;


        for (int i = 0; i < n1; i++) {
            Tumor_Cell nb = G.GetAgent(hood[i]);


            if (nb == null) {
                emptyCount++;
            } else {
                if (nb.type == 0) {
                    growCount++;
                } else if (nb.type == 1) {
                    goCount++;
                }
                goSum += nb.g;
                growSum += 1.0 - nb.g;
                double nbO2 = G.O2.Get(nb.Xsq(), nb.Ysq());
                if (nbO2 < 0.15) {
                    glyNeighborCount++;
                } else {
                    oxNeighborCount++;
                }
            }


        }


        int totalNeighborCells = glyNeighborCount + oxNeighborCount;
        double localGly = totalNeighborCells > 0
                ? (double) glyNeighborCount / totalNeighborCells
                : 0;

        double growFrac = Tumor_Model.PHENOTYPE_CONTINUOUS ? growSum / n1 : (double) growCount / n1;
        double goFrac = Tumor_Model.PHENOTYPE_CONTINUOUS ? goSum / n1 : (double) goCount / n1;
        double emptyFrac = (double) emptyCount / n1;


        double payoffAsGo = growFrac * Get_Payoff.goGrow(localO2)
                + goFrac   * Get_Payoff.goGO(localO2) * (1 - crowdPenalty)
                + emptyFrac * Get_Payoff.go(localO2);
        double payoffAsGrow = growFrac * Get_Payoff.growGrow(localO2) * (1 - crowdPenalty)
                + goFrac   * Get_Payoff.growGo(localO2)
                + emptyFrac * Get_Payoff.grow(localO2);

        double[] probs = G.getGoGrowProb(localO2, ATP_tally, localGly, crowdPenalty);
        double quiescProb = probs[2];

        // Fermi/pairwise-comparison update rule (Traulsen, Nowak & Pacheco 2006)

        double payoffDiff = payoffAsGo - payoffAsGrow;
        double goProb = 1.0 / (1.0 + Math.exp(-Tumor_Model.PAYOFF_SELECTION_STRENGTH * payoffDiff));
        double growProb = 1.0 - goProb;

        double effectiveQuiescProb = nearPseudopalisadeRim
                ? quiescProb * Tumor_Model.PSEUDOPALISADE_QUIESCENCE_SUPPRESSION
                : quiescProb;
        boolean wasQuiescent = quiescent;
        if (wasQuiescent) {
            quiescent = G.rng.Double() < Math.min(1.0, effectiveQuiescProb * Tumor_Model.QUIESCENT_STAY_BOOST);
        } else {
            quiescent = G.rng.Double() < effectiveQuiescProb;
        }

        // Continuous mode: payoff blends both strategies, plus the trade-off curvature term.
        // dPayoff/dg is the direction in which changing strategy would pay.
        double dPayoffDg = payoffDiff + Tumor_Model.TRADEOFF_CURVATURE * (1.0 - 2.0 * g);
        if (Tumor_Model.PHENOTYPE_CONTINUOUS) {
            payoff = (1.0 - g) * payoffAsGrow + g * payoffAsGo
                    + Tumor_Model.TRADEOFF_CURVATURE * g * (1.0 - g);
        } else {
            payoff = (type == 1) ? payoffAsGo : payoffAsGrow;
        }

        double localVEGF = G.VEGF.Get(Xsq(), Ysq());
        double vegfBenefit = 1.0 / (1.0 + Math.exp(-Tumor_Model.VEGF_BENEFIT_STEEPNESS * (localVEGF - Tumor_Model.VEGF_BENEFIT_HALF_POINT)));
        payoff += Tumor_Model.VEGF_BENEFIT_SCALE * vegfBenefit;

        ATP_tally = ATP_tally + payoff;

        double vegfSecretedThisStep = Tumor_Model.VEGF_SECRETION_RATE * Get_Payoff.hypScore(localO2);
        ATP_tally -= Tumor_Model.VEGF_PRODUCTION_COST_SCALE * vegfSecretedThisStep;


        //Some probability the cell doesn't do anything (inert)
        if(!quiescent){
            //int selfIdx = G.I(Xsq(), Ysq());
            //boolean nearPseudopalisadeRim = G.nearPseudopalisadeTrigger(selfIdx, Tumor_Model.PSEUDOPALISADE_RIM_RADIUS_PX);
            double pseudopalisadeBoost = nearPseudopalisadeRim ? Tumor_Model.PSEUDOPALISADE_MIGRATION_BOOST : 0.0;
            double boostedGoProb = Get_Payoff.clamp01(goProb + pseudopalisadeBoost);

            //Determine switching
            if (Tumor_Model.PHENOTYPE_CONTINUOUS) {
                // Plasticity: g drifts up the payoff gradient (same Fermi rule and selection strength as
                // the binary model, applied to the gradient), plus small random noise. Changing strategy
                // costs ATP in proportion to how far g moves.
                double pUp = 1.0 / (1.0 + Math.exp(-Tumor_Model.PAYOFF_SELECTION_STRENGTH * dPayoffDg));
                pUp = Get_Payoff.clamp01(pUp + pseudopalisadeBoost);
                double newG = Tumor_Model.clamp01(g + Tumor_Model.PLASTICITY_RATE * (2.0 * pUp - 1.0)
                        + G.rng.Gaussian(0.0, Tumor_Model.PLASTICITY_NOISE));
                ATP_tally -= Tumor_Model.PHENOTYPE_SWITCH_COST * Math.abs(newG - g);
                int newType = newG >= 0.5 ? 1 : 0;
                if (newType != type) G.cumulativePhenotypeSwitches++;
                g = newG;
                type = newType;
            } else if (type == 0) {
                if (G.rng.Double() < boostedGoProb) {
                    switch_count++;
                    if (switch_count >= Tumor_Model.PHENOTYPE_SWITCH_COMMITMENT) {
                        type = 1;
                        switch_count = 0;
                        ATP_tally -= Tumor_Model.PHENOTYPE_SWITCH_COST;
                        G.cumulativePhenotypeSwitches++;
                    }
                } else {
                    switch_count = 0;
                }
            } else {
                if (G.rng.Double() < growProb) {
                    switch_count++;
                    if (switch_count >= Tumor_Model.PHENOTYPE_SWITCH_COMMITMENT) {
                        type = 0;
                        switch_count = 0;
                        ATP_tally -= Tumor_Model.PHENOTYPE_SWITCH_COST;
                        G.cumulativePhenotypeSwitches++;
                    }
                } else {
                    switch_count = 0;


                }
            }


            //Determine action; movement or division
            int[] divHood = Util.MooreHood(false);
            int rawDivOptions = MapEmptyHood(divHood);
            int divOptions = 0;
            for (int i = 0; i < rawDivOptions; i++) {
                if (!G.isVessel[divHood[i]] && !G.isNecrotic[divHood[i]]) {
                    divHood[divOptions++] = divHood[i];
                }
            }

            boolean roomHere = (emptyCount>=n1*0.75) || nearPseudopalisadeRim;
            boolean willMove = Tumor_Model.PHENOTYPE_CONTINUOUS
                    ? divOptions > 0 && roomHere
                      && G.rng.Double() < Get_Payoff.clamp01(g * Tumor_Model.MOVE_PROB_MAX + pseudopalisadeBoost)
                    : (type==1)&&divOptions>0&&roomHere&&G.rng.Double()<boostedGoProb;

            if (willMove) {
                //Chemotaxic component; can be removed later on
                int bestIdx = -1;
                double bestO2 = -1.0;
                for (int i = 0; i < divOptions; i++) {
                    int currentIdx = divHood[i];
                    int nx = G.ItoX(currentIdx);
                    int ny = G.ItoY(currentIdx);
                    double currentO2 = G.O2.Get(nx, ny);




                    if (currentO2 > bestO2) {
                        bestO2 = currentO2;
                        bestIdx = currentIdx;
                    }
                }


                int moveIdx = divHood[G.rng.Int(divOptions)];


                double fleeUrgency = Get_Payoff.hypScore(localO2);
                double rimChemotaxisBoost = nearPseudopalisadeRim ? Tumor_Model.PSEUDOPALISADE_CHEMOTAXIS_BOOST : 0.0;
                double effectiveChemotaxisBias = Math.min(1.0,
                        Tumor_Model.chemotaxisBias + (1 - Tumor_Model.chemotaxisBias) * fleeUrgency + rimChemotaxisBoost);


                if(G.rng.Double()<effectiveChemotaxisBias){
                    MoveSQ(bestIdx);
                }
                else{
                    MoveSQ(moveIdx);
                }
                ATP_tally -= 5;
                double chiMdx = Xsq() - G.xDim / 2.0 - chiDx0, chiMdy = Ysq() - G.yDim / 2.0 - chiDy0;
                for (int b = 0; b < 2; b++) if (chiR2 >= G.chiBandR2[b]) {
                    G.chiMoves[b]++; G.chiMoveSq[b] += chiMdx * chiMdx + chiMdy * chiMdy;
                }

                double dxCenter = Xsq() - G.xDim / 2.0;
                double dyCenter = Ysq() - G.yDim / 2.0;
                double distFromCenter = Math.sqrt(dxCenter * dxCenter + dyCenter * dyCenter);
                if (distFromCenter > G.maxInvasionDistancePx) {
                    G.maxInvasionDistancePx = distFromCenter;
                }

            }else if ((ATP_tally >= 1500) && divOptions > 0) {
                int targetIdx = divHood[G.rng.Int(divOptions)];
                for (int b = 0; b < 2; b++) if (chiR2 >= G.chiBandR2[b]) G.chiDivs[b]++;
                Tumor_Cell d = G.NewAgentSQ(targetIdx);
                d.type = type;
                if (Tumor_Model.PHENOTYPE_CONTINUOUS) {   // inheritance with small variation
                    d.g = Tumor_Model.clamp01(g + G.rng.Gaussian(0.0, Tumor_Model.MUTATION_SD));
                    d.type = d.g >= 0.5 ? 1 : 0;
                }
                d.ATP_tally = ATP_tally / 2.0;
                ATP_tally /= 2.0;
            }
        }

        double baseDeathProb = (type == 0) ? 0.005 : 0.006; //  metabolic cost either strategy
        double maxHypoxicDeathProb = (type == 0) ? 0.30 : 0.20; // Grow cells more vulnerable to O2 disruption
        if (Tumor_Model.PHENOTYPE_CONTINUOUS) {   // blend by trait
            baseDeathProb = 0.005 * (1 - g) + 0.006 * g;
            maxHypoxicDeathProb = 0.30 * (1 - g) + 0.20 * g;
        }
        // FIX 3b: hypoxic death used hypScore^2, which kills ~18%/day of Grow cells already at O2 0.1,
        // so no hypoxic (glycolytic) population could ever exist. Cells switch to glycolysis precisely to
        // survive hypoxia; death now rises steeply only near anoxia (half-max at HYPOXIC_DEATH_O2).
        double hypoxiaSeverity = 1.0 / (1.0 + Math.exp((localO2 - Tumor_Model.HYPOXIC_DEATH_O2) / Tumor_Model.HYPOXIC_DEATH_WIDTH));
        double deathProb = baseDeathProb + hypoxiaSeverity * (maxHypoxicDeathProb - baseDeathProb);

        if (emptyCount == n1) {
            deathProb += 0.05;
        }
        if (quiescent) {
            deathProb *= Tumor_Model.quiescentDeathProtection;
        }
        if (nearPseudopalisadeRim) {
            deathProb *= Tumor_Model.PSEUDOPALISADE_APOPTOSIS_MULTIPLIER;
        }

        double localChemo = G.chemo.Get(Xsq(), Ysq());
        double chemoKillProb = Tumor_Model.CHEMO_KILL_MAX * (localChemo / (localChemo + Tumor_Model.CHEMO_EC50));
        if (quiescent) {
            chemoKillProb *= Tumor_Model.CHEMO_QUIESCENT_RESISTANCE_FACTOR;
        }
        if (Tumor_Model.PHENOTYPE_CONTINUOUS) {
            chemoKillProb *= 1.0 - g * (1.0 - Tumor_Model.CHEMO_GO_RESISTANCE_FACTOR);
        } else if (type == 1) {
            // Go cells are the less-proliferative, migratory strategy -- SN-38 is an
            // S-phase-dependent topo I poison, so it should be less lethal here than to
            // Grow cells. Stacks multiplicatively with the quiescent factor above for a
            // quiescent Go cell (doubly non-cycling), which is an intentional simplification.
            chemoKillProb *= Tumor_Model.CHEMO_GO_RESISTANCE_FACTOR;
        }
        deathProb += chemoKillProb;

        // Immune pressure: O2-gated (T-cell access/function requires perfusion) and
        // TAM-shielded (local crowding suppresses it). Go cells specifically need low
        // crowding to move (roomHere requires emptyCount >= 75% of the neighborhood), so
        // this predicts Go cells should face more immune pressure than Grow cells on
        // average -- not hardcoded by type, it just falls out of where each strategy
        // spends its time.
        double immuneO2Term = localO2 / (localO2 + Tumor_Model.IMMUNE_O2_HALF_SAT);
        double tamShielding = 1.0 - Tumor_Model.IMMUNE_TAM_SHIELDING_STRENGTH * crowdPenalty;
        double immunePressureProb = Tumor_Model.IMMUNE_PRESSURE_MAX * immuneO2Term * Math.max(0.0, tamShielding);
        deathProb += immunePressureProb;

        deathProb = Math.min(1.0, deathProb);
        if (ATP_tally < 0 || G.rng.Double() < deathProb) {
            boolean diedHypoxic = localO2 < 0.15;
            boolean diedNecrotic = G.rng.Double() < Tumor_Model.necrosisProbability(localO2);
            G.sumDeathO2 += localO2;
            G.minDeathO2 = Math.min(G.minDeathO2, localO2);
            G.maxDeathO2 = Math.max(G.maxDeathO2, localO2);
            G.deathO2Count++;
            if (diedNecrotic) {
                G.isNecrotic[G.I(Xsq(), Ysq())] = true;
            }
            G.recordDeath(type, diedHypoxic);
            Dispose();
        }



    }




}