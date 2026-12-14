$PROBLEM Model R: Nguyen 2026 -- population predictions, all parameters fixed (Table S3)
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
IBW = 45.5 + 0.9 * (HT - 152)                        ; formula not printed in the publication
IF (SEX.EQ.1) IBW = 50 + 0.9 * (HT - 152)
ABW = IBW + 0.4 * (WT - IBW)
TVCL = THETA(1) * (CG / THETA(3))**THETA(2)
TVV1 = THETA(4) * (ABW / THETA(6))**THETA(5)
TVQ  = THETA(7)
TVV2 = THETA(8)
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
(3.3223 FIX)   ; THETA(1) CL, L/h
(0.777765 FIX)   ; THETA(2) exponent of CG
(62.41 FIX)   ; THETA(3) reference CG
(17.0538 FIX)   ; THETA(4) V1, L
(0.921166 FIX)   ; THETA(5) exponent of ABW
(54 FIX)   ; THETA(6) reference ABW, kg
(2.19082 FIX)   ; THETA(7) Q, L/h
(8.83048 FIX)   ; THETA(8) V2, L
(0.2 FIX)   ; THETA(9) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(10) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V1 Q V2 NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_R
