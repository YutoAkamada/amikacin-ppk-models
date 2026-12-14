$PROB
Model A: Bressolle 1996 (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CLS  : 0.3 : renal CL slope on 0.06*CG (mean)
CV_CLS  : 0.467 : CV of TH_CLS
TH_CLI0 : -1.74 : non-renal CL intercept, L/h (mean)
TH_CLIH : 0.0317 : non-renal CL per cm height
CV_CLI  : 0.397 : CV of non-renal CL
TH_V10  : 1.89 : V1 intercept, L (mean)
TH_V1W  : 0.238 : V1 per kg (mean)
CV_V1   : 0.0808 : CV of V1
TH_K12  : 0.133 : k12, 1/h (mean)
CV_K12  : 0.274 : CV of k12
TH_K21  : 0.112 : k21, 1/h (mean)
CV_K21  : 0.4 : CV of k21
CONVERT : 1 : 1 = arithmetic means converted to lognormal medians (main); 0 = means used

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double CG = (140.0 - AGE) * WT / (72.0 * SCR) * (SEX == 1 ? 1.0 : 0.85);   // Cockcroft-Gault, mL/min
double F_CLS = CONVERT == 1 ? TH_CLS / sqrt(1 + CV_CLS * CV_CLS) : TH_CLS;
double F_CLI = CONVERT == 1 ? (TH_CLI0 + TH_CLIH * HT) / sqrt(1 + CV_CLI * CV_CLI) : (TH_CLI0 + TH_CLIH * HT);
double V1 = CONVERT == 1 ? (TH_V10 + TH_V1W * WT) / sqrt(1 + CV_V1 * CV_V1) : (TH_V10 + TH_V1W * WT);
double K12 = CONVERT == 1 ? TH_K12 / sqrt(1 + CV_K12 * CV_K12) : TH_K12;
double K21 = CONVERT == 1 ? TH_K21 / sqrt(1 + CV_K21 * CV_K21) : TH_K21;
double CL = F_CLS * 0.06 * CG + F_CLI;
double Q  = K12 * V1;
double V2 = Q / K21;

$TABLE
capture PRED = CENT / V1;
