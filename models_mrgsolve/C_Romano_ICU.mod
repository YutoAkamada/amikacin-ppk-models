$PROB
Model C: Romano (ICU) 1998 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL     : 0.934 : CL per Jelliffe clearance
TH_V      : 0.393 : V, L/kg
TH_SEPS   : 0.246 : fractional increase of V with sepsis
SEPSIS_ON : 1 : 1 = sepsis effect (positive blood culture as proxy, main); 0 = removed

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double CL_JELLIFFE = (98.0 - 0.8 * (AGE - 20.0)) / SCR * (SEX == 1 ? 1.0 : 0.9);   // mL/min
double CL = TH_CL * CL_JELLIFFE * 0.06;
double V  = TH_V * WT * (1 + TH_SEPS * SEPS * SEPSIS_ON);   // trauma = 0

$TABLE
capture PRED = CENT / V;
