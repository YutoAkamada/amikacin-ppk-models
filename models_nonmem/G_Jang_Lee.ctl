$PROBLEM Model G: Jang 2011, simplified by Lee 2022 -- population predictions, all parameters fixed (Table S3)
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
TVCL = THETA(1) + THETA(2) * CG / THETA(3)
TVV  = THETA(4) + THETA(5) * WT / THETA(6)
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(7)**2 * IPRED**2 + THETA(8)**2)
Y = IPRED + W * EPS(1)

$THETA
(1.4 FIX)   ; THETA(1) non-renal CL, L/h
(1.42 FIX)   ; THETA(2) renal CL at CG 71.2, L/h
(71.2 FIX)   ; THETA(3) reference CG, mL/min
(10.8 FIX)   ; THETA(4) V intercept, L
(7.24 FIX)   ; THETA(5) V per 57 kg, L
(57 FIX)   ; THETA(6) reference weight, kg
(0.2 FIX)   ; THETA(7) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(8) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_G
