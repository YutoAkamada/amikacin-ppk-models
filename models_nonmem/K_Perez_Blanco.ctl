$PROBLEM Model K: Perez-Blanco 2020 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
K09 = 0.7
A09 = -0.329
C09 = 144
IF (SEX.EQ.1) THEN
  K09 = 0.9
  A09 = -0.411
  C09 = 141
ENDIF
RLO = SCR / K09
IF (RLO.GT.1) RLO = 1
RHI = SCR / K09
IF (RHI.LT.1) RHI = 1
EG09 = C09 * RLO**A09 * RHI**(-1.209) * 0.993**AGE     ; CKD-EPI 2009, mL/min/1.73 m2
BSAM = SQRT(WT * HT / 3600)                         ; Mosteller
EGFR = EG09 * BSAM / 1.73                           ; de-indexed, mL/min
TVCL = (THETA(1) + THETA(2) * EGFR / THETA(3)) * THETA(4)**VCM
TVV  = THETA(5) * (ALB / THETA(7))**THETA(6) * (1 + THETA(8) * (WT - THETA(9)))
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(10)**2 * IPRED**2 + THETA(11)**2)
Y = IPRED + W * EPS(1)

$THETA
(0.525 FIX)   ; THETA(1) non-renal CL, L/h
(4.78 FIX)   ; THETA(2) renal CL at eGFR 98, L/h
(98 FIX)   ; THETA(3) reference eGFR, mL/min
(0.774 FIX)   ; THETA(4) factor with vancomycin
(26.3 FIX)   ; THETA(5) V, L
(-0.517 FIX)   ; THETA(6) exponent of albumin
(2.9 FIX)   ; THETA(7) reference albumin, g/dL
(0.00609 FIX)   ; THETA(8) V change per kg
(70 FIX)   ; THETA(9) reference weight, kg
(0.2 FIX)   ; THETA(10) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(11) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_K
