$PROB
Model K: Perez-Blanco 2020 (1-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL0   : 0.525 : non-renal CL, L/h
TH_CLR   : 4.78 : renal CL at reference eGFR, L/h
EGFR_REF : 98 : reference eGFR, mL/min
TH_VCM   : 0.774 : factor with vancomycin
TH_V     : 26.3 : V, L
TH_VALB  : -0.517 : exponent of albumin
ALB_REF  : 2.9 : reference albumin, g/dL
TH_VW    : 0.00609 : V change per kg
WT_REF   : 70 : reference weight, kg
BSA_FORM : 0 : 0 = Mosteller BSA for de-indexing (main); 1 = Du Bois

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT"

$MAIN
double K09 = SEX == 1 ? 0.9 : 0.7;
double A09 = SEX == 1 ? -0.411 : -0.329;
double C09 = SEX == 1 ? 141.0 : 144.0;
double EGFR09 = C09 * pow(fmin(SCR / K09, 1.0), A09) * pow(fmax(SCR / K09, 1.0), -1.209) * pow(0.993, AGE);   // CKD-EPI 2009, mL/min/1.73 m2
double BSA_MOSTELLER = sqrt(WT * HT / 3600.0);
double BSA_DUBOIS = 0.007184 * pow(WT, 0.425) * pow(HT, 0.725);
double EGFR = EGFR09 * (BSA_FORM == 1 ? BSA_DUBOIS : BSA_MOSTELLER) / 1.73;   // de-indexed, mL/min
double CL = (TH_CL0 + TH_CLR * EGFR / EGFR_REF) * pow(TH_VCM, VCM);
double V  = TH_V * pow(ALB / ALB_REF, TH_VALB) * (1 + TH_VW * (WT - WT_REF));

$TABLE
capture PRED = CENT / V;
