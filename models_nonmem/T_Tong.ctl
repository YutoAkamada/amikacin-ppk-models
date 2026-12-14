$PROBLEM Model T: Tong 2026 (adult amikacin, cystic fibrosis = 0) -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN3 TRANS4

$PK
BMI = WT / (HT / 100)**2
FFM = 9270 * WT / (8780 + 244 * BMI)                ; Janmahasatian
IF (SEX.EQ.1) FFM = 9270 * WT / (6680 + 216 * BMI)
KAS = 1.11 - 0.11 / (1 + (AGE / 7.1)**(-1.1))
IF (SEX.EQ.1) KAS = 0.88 + 0.12 / (1 + (AGE / THETA(8))**(-12.7))
WW = KAS * FFM
PMA = AGE + 40 / 52
PMAR = 35 + 40 / 52
SSTD = EXP(-1.22839 + 0.67190 * LOG10(PMA) + 6.27017 * EXP(-3.10940 * PMA))
FMAT = PMA**2.61 / (PMA**2.61 + 1.03**2.61)
FMATR = PMAR**2.61 / (PMAR**2.61 + 1.03**2.61)
FAGE = PMA**(-2.34) / (PMA**(-2.34) + 66.1**(-2.34))
FAGER = PMAR**(-2.34) / (PMAR**(-2.34) + 66.1**(-2.34))
TVCL = THETA(1) * (WW / 70)**0.75 * EXP(THETA(2) * (SCR - SSTD)) * FAGE / FAGER * FMAT / FMATR
TVV1 = THETA(3) * WW / 70
TVQ  = THETA(4) * (WW / 70)**0.75 * THETA(5)
TVV2 = THETA(6) * WW / 70 * THETA(7)
CL = TVCL * EXP(ETA(1))
V1 = TVV1 * EXP(ETA(2))
Q  = TVQ
V2 = TVV2
S1 = V1

$ERROR
IPRED = F
W = SQRT(THETA(9)**2 * IPRED**2 + THETA(10)**2)
Y = IPRED + W * EPS(1)

$THETA
(5.1 FIX)   ; THETA(1) CL, L/h per 70 kg
(-0.631 FIX)   ; THETA(2) effect of SCr above age standard
(28.3 FIX)   ; THETA(3) V1, L
(1.45 FIX)   ; THETA(4) Q, L/h
(0.84 FIX)   ; THETA(5) amikacin factor on Q
(24.7 FIX)   ; THETA(6) V2, L
(1.41 FIX)   ; THETA(7) amikacin factor on V2
(13.2 FIX)   ; THETA(8) male age-factor midpoint (supplementary code)
(0.2 FIX)   ; THETA(9) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(10) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V1 Q V2 NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_T
