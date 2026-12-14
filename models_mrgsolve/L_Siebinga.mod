$PROB
Model L: Siebinga 2020 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 0.0464 : CL per CrCl (adjusted weight)
TH_V     : 0.344 : V per kg adjusted weight
IBW_FORM : 0 : 0 = Devine IBW (main); 1 = Lorenz

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double IBW_DEVINE = (SEX == 1 ? 50.0 : 45.5) + 2.3 * (HT / 2.54 - 60.0);   // Devine, kg
double IBW_LORENZ = HT - 100.0 - (HT - 150.0) / (SEX == 1 ? 4.0 : 2.5);    // Lorenz, kg
double IBW = IBW_FORM == 1 ? IBW_LORENZ : IBW_DEVINE;
double AW = WT > IBW ? IBW + 0.4 * (WT - IBW) : WT;
double CRCL = (140.0 - AGE) * AW / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // CG with adjusted weight
double CL = TH_CL * CRCL;
double V  = TH_V * AW;

$TABLE
capture PRED = CENT / V;
