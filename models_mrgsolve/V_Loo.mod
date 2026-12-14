$PROB
Model V: Loo 2026 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 5.3 : CL, L/h
TH_CLCR  : 0.59 : exponent of CrCl
CRCL_REF : 103 : reference CrCl
TH_ALB   : 0.4 : exponent of albumin
ALB_REF  : 28 : reference albumin, g/L
TH_V     : 18.8 : V, L
TH_VW    : 0.73 : exponent of ABW
ABW_REF  : 60 : reference ABW, kg
ABW_ALL  : 0 : 0 = TBW when TBW <= IBW (main); 1 = formula for all

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double IBW_DEVINE = (SEX == 1 ? 50.0 : 45.5) + 2.3 * (HT / 2.54 - 60.0);   // Devine, kg
double ABW = (ABW_ALL == 1 || WT > IBW_DEVINE) ? IBW_DEVINE + 0.4 * (WT - IBW_DEVINE) : WT;   // Bauer
double CRCL = (140.0 - AGE) * ABW / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // CG with ABW
double CL = TH_CL * pow(CRCL / CRCL_REF, TH_CLCR) * pow(ALB * 10.0 / ALB_REF, TH_ALB);   // albumin g/dL -> g/L
double V  = TH_V * pow(ABW / ABW_REF, TH_VW);

$TABLE
capture PRED = CENT / V;
