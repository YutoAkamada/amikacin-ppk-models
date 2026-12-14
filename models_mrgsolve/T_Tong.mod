$PROB
Model T: Tong 2026 (adult amikacin, cystic fibrosis = 0) (2-compartment)
Typical-value equations from Table S3 (Supplemental Digital Content 1).
All parameters are fixed to the published values; nothing is estimated.
Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.

$PARAM @annotated
TH_CL    : 5.1 : CL, L/h per 70 kg FFM
TH_SCR   : -0.631 : effect of SCr above age standard
TH_V1    : 28.3 : V1, L
TH_Q     : 1.45 : Q, L/h
TH_QAMK  : 0.84 : amikacin factor on Q
TH_V2    : 24.7 : V2, L
TH_V2AMK : 1.41 : amikacin factor on V2
MALE_MID : 13.2 : male age-factor midpoint (supplementary code; 13.4 in main text)

$PARAM @covariates
AGE = 60, WT = 60, HT = 165, SCR = 0.8, SEX = 1, ALB = 3.0, VCM = 0, NSAID = 0, SEPS = 0

$PKMODEL cmt = "CENT PERIPH"

$MAIN
double BMI = WT / pow(HT / 100.0, 2);
double FFM = SEX == 1 ? 9270 * WT / (6680 + 216 * BMI) : 9270 * WT / (8780 + 244 * BMI);   // Janmahasatian
double KAS = SEX == 1 ? 0.88 + 0.12 / (1 + pow(AGE / MALE_MID, -12.7)) : 1.11 - 0.11 / (1 + pow(AGE / 7.1, -1.1));
double W = KAS * FFM;
double PMA = AGE + 40.0 / 52.0;
double PMAR = 35.0 + 40.0 / 52.0;
double SCRSTD = exp(-1.22839 + 0.67190 * log10(PMA) + 6.27017 * exp(-3.10940 * PMA));
double FMAT = pow(PMA, 2.61) / (pow(PMA, 2.61) + pow(1.03, 2.61));
double FMATR = pow(PMAR, 2.61) / (pow(PMAR, 2.61) + pow(1.03, 2.61));
double FAGE = pow(PMA, -2.34) / (pow(PMA, -2.34) + pow(66.1, -2.34));
double FAGER = pow(PMAR, -2.34) / (pow(PMAR, -2.34) + pow(66.1, -2.34));
double CL = TH_CL * pow(W / 70, 0.75) * exp(TH_SCR * (SCR - SCRSTD)) * FAGE / FAGER * FMAT / FMATR;
double V1 = TH_V1 * W / 70;
double Q  = TH_Q * pow(W / 70, 0.75) * TH_QAMK;
double V2 = TH_V2 * W / 70 * TH_V2AMK;

$TABLE
capture PRED = CENT / V1;
