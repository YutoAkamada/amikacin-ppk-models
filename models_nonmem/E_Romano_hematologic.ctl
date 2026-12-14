$PROBLEM Model E: Romano (hematologic) 1999 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
FSEX = 0.85
IF (SEX.EQ.1) FSEX = 1
CG = (140 - AGE) * WT / (72 * SCR) * FSEX          ; Cockcroft-Gault, mL/min
AML = 0
HYPO = 0
IF (ALB.LT.3.5) HYPO = 1
TVCL = THETA(1) * 0.06 * CG * (1 + THETA(2) * AML)
TVV  = THETA(3) * WT * (1 + THETA(4) * HYPO)
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(5)**2 * IPRED**2 + THETA(6)**2)
Y = IPRED + W * EPS(1)

$THETA
(1.11 FIX)   ; THETA(1) CL per 0.06*CG
(0.2 FIX)   ; THETA(2) AML effect on CL (AML set to 0)
(0.373 FIX)   ; THETA(3) V, L/kg
(0.304 FIX)   ; THETA(4) fractional increase of V with albumin < 3.5 g/dL
(0.2 FIX)   ; THETA(5) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(6) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_E
