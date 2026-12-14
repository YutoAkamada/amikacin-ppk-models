$PROBLEM Model F: Delattre 2010 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN3 TRANS4

$PK
FSEX = 0.85
IF (SEX.EQ.1) FSEX = 1
CG = (140 - AGE) * WT / (72 * SCR) * FSEX          ; Cockcroft-Gault, mL/min
TVCL = THETA(1) + THETA(2) * CG / THETA(3)
TVV1 = THETA(4)
TVQ  = THETA(5)
TVV2 = THETA(6)
CL = TVCL * EXP(ETA(1))
V1 = TVV1 * EXP(ETA(2))
Q  = TVQ
V2 = TVV2
S1 = V1

$ERROR
IPRED = F
W = SQRT(THETA(7)**2 * IPRED**2 + THETA(8)**2)
Y = IPRED + W * EPS(1)

$THETA
(0.77 FIX)   ; THETA(1) non-renal CL, L/h
(1.42 FIX)   ; THETA(2) renal CL at CG 55.5 mL/min, L/h
(55.5 FIX)   ; THETA(3) reference CG, mL/min
(19.2 FIX)   ; THETA(4) V1, L
(4.38 FIX)   ; THETA(5) Q, L/h
(9.38 FIX)   ; THETA(6) V2, L
(0.2 FIX)   ; THETA(7) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(8) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V1 Q V2 NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_F
