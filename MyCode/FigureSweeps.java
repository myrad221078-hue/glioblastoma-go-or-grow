package MyCode;

import HAL.Rand;
import HAL.Tools.FileIO;

// Batch/sweep data-generation harness for the figure-generation pipeline. Kept separate from
// Tumor_Model.java so the core simulation file stays focused on the model itself; this class is
// pure scaffolding around it, dispatched via its own main(). All CLI usage matches what previously
// lived in Tumor_Model's main() (figure-sweeps, figure-sweeps-extra, figure-sweep-shard, etc).
public class FigureSweeps {

    // Untreated settling period before the officially reported timeline begins (analogous to
    // allowing tumor engraftment before treatment starts in a real xenograft study), then reset
    // all cumulative/dosing state so the recorded run starts clean at its own tick 0.
    static void warmup(Tumor_Model m, int warmupTicks) {
        Tumor_Model.TreatmentMode original = m.treatmentMode;
        m.treatmentMode = Tumor_Model.TreatmentMode.NO_DRUG;
        for (int t = 0; t < warmupTicks; t++) {
            m.modelStep(t);
        }
        m.treatmentMode = original;
        m.resetTreatmentState();
    }

    public static void main(String[] args) {
        if(args.length>=1 && args[0].equals("figure-sweeps")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;

            System.out.println("Running Pulsed-arm replicate timeseries (-> replicates_timeseries.csv)...");
            runReplicateTimeseries("replicates_timeseries.csv", gridSize, ticks, 20);
            System.out.println("Running adherence sweep (-> adherence_sweep.csv)...");
            runAdherenceSweep("adherence_sweep.csv", gridSize, ticks);
            System.out.println("Running dose x metabolic-profile sweep (-> dose_metabolic_sweep.csv)...");
            runDoseMetabolicSweep("dose_metabolic_sweep.csv", gridSize, ticks);
            System.out.println("Running dose x adherence robustness sweep (-> dose_adherence_sweep.csv)...");
            runDoseAdherenceSweep("dose_adherence_sweep.csv", "dose_adherence_replicates.csv", gridSize, ticks);
            System.out.println("Done.");
            return;
        }

        if(args.length>=1 && args[0].equals("figure-sweeps-extra")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;

            System.out.println("Running regimen robustness sweep (-> regimen_robustness_sweep.csv)...");
            runRegimenRobustnessSweep("regimen_robustness_sweep.csv", "regimen_robustness_replicates.csv", gridSize, ticks);
            System.out.println("Running drug half-life sweep (-> halflife_timeseries.csv)...");
            runHalfLifeSweep("halflife_timeseries.csv", gridSize, ticks);
            System.out.println("Running spatial snapshot export (-> spatial_snapshots.csv)...");
            runSpatialSnapshots("spatial_snapshots.csv", gridSize, ticks);
            System.out.println("Done.");
            return;
        }

        if(args.length>=1 && args[0].equals("figure-replicates")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;
            int numReplicates = args.length>=4 ? Integer.parseInt(args[3]) : 25;
            runReplicateTimeseries("replicates_timeseries.csv", gridSize, ticks, numReplicates);
            return;
        }

        if(args.length>=1 && args[0].equals("figure-halflife")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;
            runHalfLifeSweep("halflife_timeseries.csv", gridSize, ticks);
            return;
        }

        if(args.length>=1 && args[0].equals("figure-spatial")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;
            runSpatialSnapshots("spatial_snapshots.csv", gridSize, ticks);
            return;
        }

        if(args.length>=1 && args[0].equals("figure-timeseries")){
            int ticks = args.length>=2 ? Integer.parseInt(args[1]) : 6*30*24;
            int gridSize = args.length>=3 ? Integer.parseInt(args[2]) : 260;
            System.out.println("Running headless 3-arm timeseries (-> timeseries.csv)...");
            runTimeseries("timeseries.csv", gridSize, ticks);
            System.out.println("Done.");
            return;
        }

        if(args.length>=1 && args[0].equals("figure-sweep-shard")){
            // Usage: figure-sweep-shard <name> <shardIndex> <numShards> [ticks] [gridSize]
            String name = args[1];
            int shardIndex = Integer.parseInt(args[2]);
            int numShards = Integer.parseInt(args[3]);
            int ticks = args.length>=5 ? Integer.parseInt(args[4]) : 6*30*24;
            int gridSize = args.length>=6 ? Integer.parseInt(args[5]) : 260;
            switch(name){
                case "adherence":
                    runAdherenceSweep("adherence_sweep.shard" + shardIndex + ".csv", gridSize, ticks, shardIndex, numShards);
                    break;
                case "dose-metabolic":
                    runDoseMetabolicSweep("dose_metabolic_sweep.shard" + shardIndex + ".csv", gridSize, ticks, shardIndex, numShards);
                    break;
                case "dose-adherence":
                    runDoseAdherenceSweep("dose_adherence_sweep.shard" + shardIndex + ".csv",
                            "dose_adherence_replicates.shard" + shardIndex + ".csv", gridSize, ticks, shardIndex, numShards);
                    break;
                case "regimen-robustness":
                    runRegimenRobustnessSweep("regimen_robustness_sweep.shard" + shardIndex + ".csv",
                            "regimen_robustness_replicates.shard" + shardIndex + ".csv", gridSize, ticks, shardIndex, numShards);
                    break;
                case "halflife":
                    runHalfLifeSweep("halflife_timeseries.shard" + shardIndex + ".csv", gridSize, ticks, 35, shardIndex, numShards);
                    break;
                default:
                    System.out.println("Unknown shard name: " + name);
            }
            return;
        }

        System.out.println("Usage: figure-sweeps | figure-sweeps-extra | figure-replicates | figure-halflife | "
                + "figure-spatial | figure-timeseries | figure-sweep-shard <name> <shardIndex> <numShards>");
    }

    static double[] runSingle(Tumor_Model.TreatmentMode mode, double cBaseline, double sourceValue,
                               double dosePerTick, double adherenceProb, int ticks, long seed, int gridSize){
        Get_Payoff.c_baseline = cBaseline;
        Tumor_Model model = new Tumor_Model(gridSize, gridSize, mode);
        model.rng = new Rand(seed);
        model.vesselSourceBase = sourceValue;
        model.adherenceProbability = adherenceProb;
        model.drugDosePerTick = dosePerTick;
        model.createVessel(20, sourceValue);
        model.InitTumor(Math.min(60, gridSize / 6.0), 100);
        warmup(model, 96);

        int initialTotal = -1;
        int progressionTick = -1;
        for (int t = 0; t < ticks; t++) {
            model.modelStep(t);
            if (t % model.cellStepIntervalHours == 0) {
                int[] c = model.lastPopCounts;
                int total = c[0] + c[1] + c[2] + c[3];
                if (initialTotal < 0) {
                    initialTotal = total;
                } else if (progressionTick < 0 && total >= 2 * initialTotal) {
                    progressionTick = t;
                }
            }
        }

        int[] c = model.lastPopCounts;
        int growTotal = c[0] + c[1];
        int goTotal = c[2] + c[3];
        int total = growTotal + goTotal;
        double growFrac = total > 0 ? (double) growTotal / total : Double.NaN;
        double rdi = model.cumulativeScheduledDose > 0 ? model.cumulativeDeliveredDose / model.cumulativeScheduledDose : Double.NaN;
        return new double[]{growTotal, goTotal, total, growFrac, model.cumulativeDeaths, progressionTick, rdi,
                model.totalDoseEvents, model.missedDoseEvents};
    }

    // Full per-tick timeseries for several Pulsed-arm replicates (same config, different seeds)
    static void runReplicateTimeseries(String outPath, int gridSize, int ticks, int numReplicates) {
        FileIO out = new FileIO(outPath, "w");
        out.Write("timestep,model,growGly,growOx,goGly,goOx,totalCells,drugLevel,vesselSource,"
                + "vesselIntegrity,vesselEfficiency,leakiness,normBoost,scheduledDrugOn,actuallyDosed,"
                + "deathsThisTick,growDeathsThisTick,goDeathsThisTick,growOxDeathsThisTick,growGlyDeathsThisTick,"
                + "goOxDeathsThisTick,goGlyDeathsThisTick,quiescentCount,cumulativeDeaths,meanTumorO2,rimO2,seed\n");
        for (int rep = 0; rep < numReplicates; rep++) {
            Get_Payoff.c_baseline = 15.0;
            Tumor_Model model = new Tumor_Model(gridSize, gridSize, Tumor_Model.TreatmentMode.PULSED_DRUG);
            model.rng = new Rand(1000 + rep);
            model.vesselSourceBase = 1.2;
            model.createVessel(20, 1.2);
            model.InitTumor(Math.min(60, gridSize / 6.0), 100);
            warmup(model, 96);

            for (int t = 0; t < ticks; t++) {
                model.modelStep(t);
                if (t % model.outputIntervalHours == 0) {
                    int cycleLength = model.drugOnDuration + model.pulsedOffDuration();
                    boolean scheduledOn = (t % cycleLength) < model.drugOnDuration;
                    int[] c = model.lastPopCounts;
                    int total = c[0] + c[1] + c[2] + c[3];
                    double[] vc = model.computeVesselEfficiencyComponents(model.vesselIntegrity);
                    double rimO2 = model.O2.Get(model.rimMonitorX, model.rimMonitorY);
                    out.Write(t + "," + 2 + "," + c[0] + "," + c[1] + "," + c[2] + "," + c[3] + "," + total + ","
                            + model.drugLevel + "," + model.vesselSource + "," + model.vesselIntegrity + ","
                            + vc[0] + "," + vc[1] + "," + vc[2] + "," + (scheduledOn ? 1 : 0) + ","
                            + (model.lastDrugOn ? 1 : 0) + "," + model.deathsThisTick + "," + model.growDeathsThisTick + ","
                            + model.goDeathsThisTick + "," + model.growOxDeathsThisTick + "," + model.growGlyDeathsThisTick + ","
                            + model.goOxDeathsThisTick + "," + model.goGlyDeathsThisTick + "," + model.quiescentCount + ","
                            + model.cumulativeDeaths + "," + model.lastMeanTumorO2 + ","
                            + rimO2 + "," + rep + "\n");
                }
            }
        }
        out.Close();
    }

    static void runAdherenceSweep(String outPath, int gridSize, int ticks, int shardIndex, int numShards) {
        double[] adherenceLevels = {0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
        int repsPerLevel = 30;

        FileIO out = new FileIO(outPath, "w");
        out.Write("adherenceProbability,seed,finalTotalCells,finalGrowFrac,cumulativeDeaths,progressionTick,rdi\n");
        for (int li = 0; li < adherenceLevels.length; li++) {
            if (li % numShards != shardIndex) continue;
            double adherence = adherenceLevels[li];
            for (int rep = 0; rep < repsPerLevel; rep++) {
                long seed = (long) (adherence * 1000) + rep;
                double[] r = runSingle(Tumor_Model.TreatmentMode.PULSED_DRUG, 15.0, 1.2, 2.15, adherence, ticks, seed, gridSize);
                out.Write(adherence + "," + rep + "," + r[2] + "," + r[3] + "," + (long) r[4] + ","
                        + (long) r[5] + "," + r[6] + "\n");
            }
        }
        out.Close();
    }
    static void runAdherenceSweep(String outPath, int gridSize, int ticks) {
        runAdherenceSweep(outPath, gridSize, ticks, 0, 1);
    }

    static void runDoseMetabolicSweep(String outPath, int gridSize, int ticks, int shardIndex, int numShards) {
        double[] cBaselineGrid = {5, 8, 11, 14, 17, 20, 23, 26, 30};
        double[] doseGrid = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0};
        int repsPerCell = 25;
        int endpointTicks = Math.min(ticks, 2160);

        FileIO out = new FileIO(outPath, "w");
        out.Write("cBaseline,dose,growFrac,stdGrowFrac,classification\n");
        for (int ci = 0; ci < cBaselineGrid.length; ci++) {
            if (ci % numShards != shardIndex) continue;
            double cBaseline = cBaselineGrid[ci];
            for (double dose : doseGrid) {
                double[] reps = new double[repsPerCell];
                int n = 0;
                for (int rep = 0; rep < repsPerCell; rep++) {
                    long seed = (long) (cBaseline * 1000 + dose * 100 + rep);
                    double[] r = runSingle(Tumor_Model.TreatmentMode.METRONOMIC_DRUG, cBaseline, 1.2, dose, 1.0, endpointTicks, seed, gridSize);
                    if (!Double.isNaN(r[3])) {
                        reps[n++] = r[3];
                    }
                }
                double mean = 0;
                for (int i = 0; i < n; i++) mean += reps[i];
                mean /= Math.max(n, 1);
                double var = 0;
                for (int i = 0; i < n; i++) var += (reps[i] - mean) * (reps[i] - mean);
                var /= Math.max(n, 1);
                double meanGrowFrac = n > 0 ? mean : Double.NaN;
                String classification = n == 0 ? "EXTINCT"
                        : meanGrowFrac > 0.55 ? "GROW_DOMINANT"
                        : meanGrowFrac < 0.45 ? "GO_DOMINANT" : "ROUGHLY_EQUAL";
                out.Write(cBaseline + "," + dose + "," + meanGrowFrac + "," + Math.sqrt(var) + "," + classification + "\n");
            }
        }
        out.Close();
    }
    static void runDoseMetabolicSweep(String outPath, int gridSize, int ticks) {
        runDoseMetabolicSweep(outPath, gridSize, ticks, 0, 1);
    }

    static void runDoseAdherenceSweep(String outPath, String rawOutPath, int gridSize, int ticks, int shardIndex, int numShards) {
        double[] doseGrid = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0};
        double[] adherenceLevels = {0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
        int repsPerCell = 25;
        int endpointTicks = Math.min(ticks, 2160);

        FileIO out = new FileIO(outPath, "w");
        out.Write("dose,adherenceProbability,meanGrowFrac,stdGrowFrac,meanTotalCells,stdTotalCells\n");
        FileIO rawOut = new FileIO(rawOutPath, "w");
        rawOut.Write("dose,adherenceProbability,seed,growFrac,totalCells\n");
        for (int di = 0; di < doseGrid.length; di++) {
            if (di % numShards != shardIndex) continue;
            double dose = doseGrid[di];
            for (double adherence : adherenceLevels) {
                double[] growFracs = new double[repsPerCell];
                double[] totals = new double[repsPerCell];
                int n = 0;
                for (int rep = 0; rep < repsPerCell; rep++) {
                    long seed = (long) (dose * 1000 + adherence * 100 + rep);
                    double[] r = runSingle(Tumor_Model.TreatmentMode.PULSED_DRUG, 15.0, 1.2, dose, adherence, endpointTicks, seed, gridSize);
                    if (!Double.isNaN(r[3])) {
                        growFracs[n] = r[3];
                        totals[n] = r[2];
                        n++;
                        rawOut.Write(dose + "," + adherence + "," + rep + "," + r[3] + "," + r[2] + "\n");
                    }
                }
                double mean = 0, meanTotal = 0;
                for (int i = 0; i < n; i++) { mean += growFracs[i]; meanTotal += totals[i]; }
                mean /= Math.max(n, 1);
                meanTotal /= Math.max(n, 1);
                double var = 0, varTotal = 0;
                for (int i = 0; i < n; i++) {
                    var += (growFracs[i] - mean) * (growFracs[i] - mean);
                    varTotal += (totals[i] - meanTotal) * (totals[i] - meanTotal);
                }
                var /= Math.max(n, 1);
                varTotal /= Math.max(n, 1);
                out.Write(dose + "," + adherence + "," + mean + "," + Math.sqrt(var) + ","
                        + meanTotal + "," + Math.sqrt(varTotal) + "\n");
            }
        }
        out.Close();
        rawOut.Close();
    }
    static void runDoseAdherenceSweep(String outPath, String rawOutPath, int gridSize, int ticks) {
        runDoseAdherenceSweep(outPath, rawOutPath, gridSize, ticks, 0, 1);
    }

    static void runRegimenRobustnessSweep(String outPath, String rawOutPath, int gridSize, int ticks, int shardIndex, int numShards) {
        double[] adherenceLevels = {0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
        Tumor_Model.TreatmentMode[] regimens = {Tumor_Model.TreatmentMode.METRONOMIC_DRUG, Tumor_Model.TreatmentMode.PULSED_DRUG};
        int repsPerCell = 25;

        FileIO out = new FileIO(outPath, "w");
        out.Write("regimen,adherenceProbability,meanGrowFrac,stdGrowFrac\n");
        FileIO rawOut = new FileIO(rawOutPath, "w");
        rawOut.Write("regimen,adherenceProbability,seed,growFrac,totalDoseEvents,missedDoseEvents\n");
        int cellIdx = 0;
        for (Tumor_Model.TreatmentMode regimen : regimens) {
            for (double adherence : adherenceLevels) {
                boolean mine = (cellIdx % numShards == shardIndex);
                cellIdx++;
                if (!mine) continue;
                double[] reps = new double[repsPerCell];
                int n = 0;
                for (int rep = 0; rep < repsPerCell; rep++) {
                    long seed = (long) (regimen.ordinal() * 100000 + adherence * 1000 + rep);
                    double[] r = runSingle(regimen, 15.0, 1.2, 2.15, adherence, ticks, seed, gridSize);
                    if (!Double.isNaN(r[3])) {
                        reps[n++] = r[3];
                        rawOut.Write(regimen.name() + "," + adherence + "," + rep + "," + r[3] + ","
                                + (long) r[7] + "," + (long) r[8] + "\n");
                    }
                }
                double mean = 0;
                for (int i = 0; i < n; i++) mean += reps[i];
                mean /= Math.max(n, 1);
                double var = 0;
                for (int i = 0; i < n; i++) var += (reps[i] - mean) * (reps[i] - mean);
                var /= Math.max(n, 1);
                out.Write(regimen.name() + "," + adherence + "," + mean + "," + Math.sqrt(var) + "\n");
            }
        }
        out.Close();
        rawOut.Close();
    }
    static void runRegimenRobustnessSweep(String outPath, String rawOutPath, int gridSize, int ticks) {
        runRegimenRobustnessSweep(outPath, rawOutPath, gridSize, ticks, 0, 1);
    }


    static void runHalfLifeSweep(String outPath, int gridSize, int ticks, int repsPerHalfLife, int shardIndex, int numShards) {
        double[] halfLives = new double[12];
        for (int i = 0; i < halfLives.length; i++) {
            halfLives[i] = 200 + i * (480 - 200) / (double) (halfLives.length - 1);
        }

        FileIO out = new FileIO(outPath, "w");
        out.Write("halfLife,timestep,totalCells,growFrac,drugLevel\n");
        for (int hi = 0; hi < halfLives.length; hi++) {
            if (hi % numShards != shardIndex) continue;
            double hl = halfLives[hi];
            int numPoints = ticks / 2;
            double[] sumTotal = new double[numPoints];
            double[] sumGrowFrac = new double[numPoints];
            double[] sumDrug = new double[numPoints];
            int[] nGrowFrac = new int[numPoints];
            int[] timestepAt = new int[numPoints];

            for (int rep = 0; rep < repsPerHalfLife; rep++) {
                Get_Payoff.c_baseline = 15.0;
                Tumor_Model model = new Tumor_Model(gridSize, gridSize, Tumor_Model.TreatmentMode.PULSED_DRUG);
                model.rng = new Rand((long) (hl * 1000) + rep);
                model.vesselSourceBase = 1.2;
                model.drugHalfLife = hl;
                model.drugEliminationRate = Math.log(2.0) / hl;
                model.createVessel(20, 1.2);
                model.InitTumor(Math.min(60, gridSize / 6.0), 100);
                warmup(model, 96);

                int idx = 0;
                for (int t = 0; t < ticks; t++) {
                    model.modelStep(t);
                    if (t % model.outputIntervalHours == 0) {
                        int[] c = model.lastPopCounts;
                        int total = c[0] + c[1] + c[2] + c[3];
                        sumTotal[idx] += total;
                        sumDrug[idx] += model.drugLevel;
                        if (total > 0) {
                            sumGrowFrac[idx] += (double) (c[0] + c[1]) / total;
                            nGrowFrac[idx]++;
                        }
                        timestepAt[idx] = t;
                        idx++;
                    }
                }
            }

            for (int idx = 0; idx < numPoints; idx++) {
                double meanTotal = sumTotal[idx] / repsPerHalfLife;
                double meanGrowFrac = nGrowFrac[idx] > 0 ? sumGrowFrac[idx] / nGrowFrac[idx] : Double.NaN;
                double meanDrug = sumDrug[idx] / repsPerHalfLife;
                out.Write(hl + "," + timestepAt[idx] + "," + meanTotal + "," + meanGrowFrac + "," + meanDrug + "\n");
            }
        }
        out.Close();
    }
    static void runHalfLifeSweep(String outPath, int gridSize, int ticks) {
        runHalfLifeSweep(outPath, gridSize, ticks, 35, 0, 1);
    }

    static void runSpatialSnapshots(String outPath, int gridSize, int ticks) {
        int q = ticks / 4;
        int[] snapshotTicks = {0, roundToCellStep(q), roundToCellStep(2 * q), roundToCellStep(3 * q), roundToCellStep(ticks - 24)};
        Tumor_Model.TreatmentMode[] modes = {Tumor_Model.TreatmentMode.NO_DRUG, Tumor_Model.TreatmentMode.METRONOMIC_DRUG, Tumor_Model.TreatmentMode.PULSED_DRUG};
        String[] armNames = {"No Drug", "Metronomic", "Pulsed"};

        FileIO out = new FileIO(outPath, "w");
        out.Write("arm,day,x,y,type,localO2,isVessel\n");
        for (int i = 0; i < modes.length; i++) {
            Get_Payoff.c_baseline = 15.0;
            Tumor_Model model = new Tumor_Model(gridSize, gridSize, modes[i]);
            model.vesselSourceBase = 1.2;
            model.createVessel(20, 1.2);
            model.InitTumor(Math.min(60, gridSize / 6.0), 100);
            warmup(model, 96);

            int snapIdx = 0;
            for (int t = 0; t <= snapshotTicks[snapshotTicks.length - 1]; t++) {
                model.modelStep(t);
                if (snapIdx < snapshotTicks.length && t == snapshotTicks[snapIdx]) {
                    for (int v = 0; v < model.VesselLen; v++) {
                        int idx = model.VesselSites[v];
                        out.Write(armNames[i] + "," + (t / 24) + "," + model.ItoX(idx) + "," + model.ItoY(idx)
                                + "," + (-1) + "," + model.O2.Get(idx) + ",1\n");
                    }
                    for (Tumor_Cell cell : model) {
                        double o2 = model.O2.Get(cell.Xsq(), cell.Ysq());
                        out.Write(armNames[i] + "," + (t / 24) + "," + cell.Xsq() + "," + cell.Ysq() + "," + cell.type + "," + o2 + ",0\n");
                    }
                    snapIdx++;
                }
            }
        }
        out.Close();
    }

    static int roundToCellStep(int t) {
        return (Math.max(t, 0) / 24) * 24;
    }

    static void runTimeseries(String outPath, int gridSize, int ticks) {
        FileIO out = new FileIO(outPath, "w");
        out.Write("timestep,model,growGly,growOx,goGly,goOx,totalCells,drugLevel,vesselSource,vesselIntegrity,"
                + "vesselEfficiency,leakiness,normBoost,scheduledDrugOn,actuallyDosed,deathsThisTick,"
                + "growDeathsThisTick,goDeathsThisTick,growOxDeathsThisTick,growGlyDeathsThisTick,"
                + "goOxDeathsThisTick,goGlyDeathsThisTick,quiescentCount,cumulativeDeaths,meanTumorO2,rimO2\n");

        Get_Payoff.c_baseline = 15.0;
        Tumor_Model[] models = new Tumor_Model[3];
        models[0] = new Tumor_Model(gridSize, gridSize, Tumor_Model.TreatmentMode.NO_DRUG);
        models[1] = new Tumor_Model(gridSize, gridSize, Tumor_Model.TreatmentMode.METRONOMIC_DRUG);
        models[2] = new Tumor_Model(gridSize, gridSize, Tumor_Model.TreatmentMode.PULSED_DRUG);
        for (int i = 0; i < models.length; i++) {
            Tumor_Model m = models[i];
            // Fixed per-arm seed so this reference run (fig3 panel a in particular illustrates
            // missed doses from this exact seed) is reproducible across regenerations instead of
            // silently varying -- with the default rng, some seeds happen to adhere to every dose
            // and the "Dose missed" shading never appears even though the mechanism works fine.
            m.rng = new Rand(7000 + i);
            m.vesselSourceBase = 1.2;
            m.createVessel(20, 1.2);
            m.equilibrateOxygen(35);
            m.InitTumor(Math.min(60, gridSize / 6.0), 100);
            warmup(m, 96);
        }

        for (int tick = 0; tick < ticks; tick++) {
            for (int i = 0; i < models.length; i++) {
                models[i].modelStep(tick);
                if (tick % models[i].outputIntervalHours == 0) {
                    models[i].writeTimeseriesRow(out, tick, i);
                }
            }
        }
        out.Close();
    }
}


