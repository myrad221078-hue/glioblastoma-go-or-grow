package MyCode;

public class Get_Payoff {


    public static double OX_met = 640.0;
    public static double GLY_met = 400.0;
    public static double c_baseline = 15.0;

    // Interaction-specific tuning constants (previously inline literals: 0.3, 1.5, 2.0)
    public static double GROW_GO_COOPERATION_BONUS = 0.3;    // growGo: bonus when a Go neighbor frees up space/resources
    public static double GO_COMPETITION_PENALTY_SCALE = 1.5; // goGO: extra cost from competing for the same migration paths
    public static double GO_TRAPPED_PENALTY_SCALE = 2.0;     // goGrow: extra O2-scaled cost from being trapped, unable to move


    public static double baseline(double O2){
        double o=oxyScore(O2);
        double h=hypScore(O2);
        return oxygenMultiplier(O2)*o*OX_met + h*GLY_met;
    }


    public static double clamp01(double x) {
        if (x < 0) return 0;
        if (x > 1) return 1;
        return x;
    }


    // FIX 3: the payoff's oxygen sensitivity used the Michaelis-Menten CONSUMPTION constant (0.05),
    // which made oxygenMultiplier ~1 at every realistic O2, so the game ignored oxygen. It now has its
    // own half-saturation constant (0.6, as in the payoff-matrix slide). Overridable: payoffKmO2=...
    public static double PAYOFF_KM_O2 = 0.6;
    public static double oxygenMultiplier(double O2){ return O2/(O2+PAYOFF_KM_O2); }
    public static double OXY_SIGMOID_STEEPNESS = 5.0;
    public static double OXY_SIGMOID_MIDPOINT = 0.4;
    public static double OXY_SCORE_FLOOR = 0.10;    // residual oxidative capacity even near total anoxia
    public static double OXY_SCORE_CEILING = 0.80;  // cap on oxidative commitment -- preserves a constitutive
    // aerobic-glycolysis floor even at full O2 (the Warburg effect)

    public static double oxyScore(double O2) {
        double x = clamp01(O2);
        double rawSigmoid = 1.0 / (1.0 + Math.exp(-OXY_SIGMOID_STEEPNESS * (x - OXY_SIGMOID_MIDPOINT)));
        return OXY_SCORE_FLOOR + (OXY_SCORE_CEILING - OXY_SCORE_FLOOR) * rawSigmoid;
    }

    public static double hypScore(double O2) {
        return 1.0 - oxyScore(O2);
    }


    //Interaction based methods
    public static double growGrow(double O2) {
        double oxidativeTerm = oxygenMultiplier(O2) * oxyScore(O2) * OX_met;
        double glycolyticFloor = hypScore(O2) * GLY_met;
        return oxygenMultiplier(O2) * oxidativeTerm + glycolyticFloor;
    }


    public static double growGo(double O2) {
        //Grow benefits from a Go neighbor moving away and leaving space + resources
        return baseline(O2) * (1.0 + GROW_GO_COOPERATION_BONUS * oxygenMultiplier(O2));
    }


    public static double goGO(double O2) {
        //Go cells are packed together, they all compete for the same migration paths
        double oxidativeTerm = oxygenMultiplier(O2) * oxyScore(O2) * OX_met;
        double glycolyticFloor = hypScore(O2) * GLY_met;
        return oxygenMultiplier(O2) * oxidativeTerm + glycolyticFloor - (c_baseline * GO_COMPETITION_PENALTY_SCALE);
    }


    public static double goGrow(double O2) {
        //Go is trapped by Grow, no room to move, must expend more energy, and the more O2 there is, less justification to move
        return baseline(O2) - c_baseline * (1.0 + GO_TRAPPED_PENALTY_SCALE * oxygenMultiplier(O2));
    }


    //Non-interaction methods:


    public static double go (double O2){
        return baseline(O2)-c_baseline;
    }


    public static double grow (double O2){
        return baseline(O2);


    }
}