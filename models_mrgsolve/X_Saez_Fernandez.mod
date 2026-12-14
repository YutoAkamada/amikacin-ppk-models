$PROB
Model X: Saez Fernandez 2019 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 5.15 : CL at reference eGFR, L/h
EGFR_REF : 89 : reference eGFR, mL/min
TH_V     : 0.42 : V, L/kg

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double PCR = SCR * 88.4;   // umol/L
double XRLM = (SEX == 1) ? (PCR < 180 ? 2.56 + 0.00968 * (180 - PCR) : 2.56 - 0.926 * log(PCR / 180))
                         : (PCR < 150 ? 2.50 + 0.0121 * (150 - PCR) : 2.50 - 0.926 * log(PCR / 150));
double EGFR_RLM = exp(XRLM - 0.0158 * AGE + 0.438 * log(AGE));   // revised Lund-Malmo, mL/min/1.73 m2
double BSA_DUBOIS = 0.007184 * pow(WT, 0.425) * pow(HT, 0.725);
double EGFR = EGFR_RLM * BSA_DUBOIS / 1.73;   // de-indexed, mL/min
double CL = TH_CL * EGFR / EGFR_REF;
double V  = TH_V * WT;

$TABLE
capture PRED = CENT / V;
