$PROBLEM Model X: Saez Fernandez 2019 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
PCR = SCR * 88.4                                    ; umol/L
IF (SEX.EQ.1) THEN
  XR = 2.56 - 0.926 * LOG(PCR / 180)
  IF (PCR.LT.180) XR = 2.56 + 0.00968 * (180 - PCR)
ELSE
  XR = 2.50 - 0.926 * LOG(PCR / 150)
  IF (PCR.LT.150) XR = 2.50 + 0.0121 * (150 - PCR)
ENDIF
EGRLM = EXP(XR - 0.0158 * AGE + 0.438 * LOG(AGE))      ; revised Lund-Malmo, mL/min/1.73 m2
BSAD = 0.007184 * WT**0.425 * HT**0.725              ; Du Bois
EGFR = EGRLM * BSAD / 1.73                          ; de-indexed, mL/min
TVCL = THETA(1) * EGFR / THETA(2)
TVV  = THETA(3) * WT
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(4)**2 * IPRED**2 + THETA(5)**2)
Y = IPRED + W * EPS(1)

$THETA
(5.15 FIX)   ; THETA(1) CL at eGFR 89, L/h
(89 FIX)   ; THETA(2) reference eGFR, mL/min
(0.42 FIX)   ; THETA(3) V, L/kg
(0.2 FIX)   ; THETA(4) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(5) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_X
