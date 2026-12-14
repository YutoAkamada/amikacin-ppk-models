$PROBLEM Model O: Yamamoto 2025 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
KAPA = 0.7
ALFA = -0.241
FFEM = 1.012
IF (SEX.EQ.1) THEN
  KAPA = 0.9
  ALFA = -0.302
  FFEM = 1
ENDIF
SLO = SCR / KAPA
IF (SLO.GT.1) SLO = 1
SHI = SCR / KAPA
IF (SHI.LT.1) SHI = 1
EG21 = 142 * SLO**ALFA * SHI**(-1.200) * 0.9938**AGE * FFEM     ; CKD-EPI 2021, mL/min/1.73 m2
TVCL = THETA(1) * (EG21 / THETA(3))**THETA(2)
TVV  = THETA(4) * (WT / THETA(6))**THETA(5)
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(7)**2 * IPRED**2 + THETA(8)**2)
Y = IPRED + W * EPS(1)

$THETA
(2.47 FIX)   ; THETA(1) CL, L/h
(0.49 FIX)   ; THETA(2) exponent of eGFR
(120 FIX)   ; THETA(3) reference eGFR
(22.08 FIX)   ; THETA(4) V, L
(0.67 FIX)   ; THETA(5) exponent of weight
(70 FIX)   ; THETA(6) reference weight
(0.2 FIX)   ; THETA(7) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(8) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_O
