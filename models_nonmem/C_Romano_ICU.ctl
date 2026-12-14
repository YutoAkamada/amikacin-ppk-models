$PROBLEM Model C: Romano (ICU) 1998 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
FJ = 0.9
IF (SEX.EQ.1) FJ = 1
CLJ = (98 - 0.8 * (AGE - 20)) / SCR * FJ             ; Jelliffe, mL/min
TVCL = THETA(1) * CLJ * 0.06
TVV  = THETA(2) * WT * (1 + THETA(3) * SEPS)     ; trauma = 0
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(4)**2 * IPRED**2 + THETA(5)**2)
Y = IPRED + W * EPS(1)

$THETA
(0.934 FIX)   ; THETA(1) CL per Jelliffe clearance
(0.393 FIX)   ; THETA(2) V, L/kg
(0.246 FIX)   ; THETA(3) fractional increase of V with sepsis (positive blood culture as proxy)
(0.2 FIX)   ; THETA(4) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(5) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_C
