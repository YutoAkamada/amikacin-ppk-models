$PROBLEM Model U: Sitaruno 2026 -- population predictions, all parameters fixed (Table S3)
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
BSAD = 0.007184 * WT**0.425 * HT**0.725              ; Du Bois
EGFR = EG21 * BSAD / 1.73                           ; de-indexed, mL/min
TVCL = THETA(1) * (EGFR / THETA(3))**THETA(2)
TVV  = THETA(4)
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(5)**2 * IPRED**2 + THETA(6)**2)
Y = IPRED + W * EPS(1)

$THETA
(2.62 FIX)   ; THETA(1) CL, L/h
(0.95 FIX)   ; THETA(2) exponent of eGFR
(80 FIX)   ; THETA(3) reference eGFR, mL/min
(21.91 FIX)   ; THETA(4) V, L
(0.2 FIX)   ; THETA(5) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(6) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_U
