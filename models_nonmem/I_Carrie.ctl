$PROBLEM Model I: Carrie 2020 (non-CRRT) -- population predictions, all parameters fixed (Table S3)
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
BMI = WT / (HT / 100)**2
IBWL = HT - 100 - (HT - 150) / 2.5                ; Lorenz IBW, kg
IF (SEX.EQ.1) IBWL = HT - 100 - (HT - 150) / 4
ABW = WT
IF (BMI.GT.30) ABW = IBWL + 0.43 * (WT - IBWL)
TVCL = THETA(1) * (CG / THETA(3))**THETA(2)
TVV1 = THETA(4) * (CG / THETA(3))**THETA(5) * (ABW / THETA(7))**THETA(6)
TVQ  = THETA(8)
TVV2 = THETA(9)
CL = TVCL * EXP(ETA(1))
V1 = TVV1 * EXP(ETA(2))
Q  = TVQ
V2 = TVV2
S1 = V1

$ERROR
IPRED = F
W = SQRT(THETA(10)**2 * IPRED**2 + THETA(11)**2)
Y = IPRED + W * EPS(1)

$THETA
(3.02 FIX)   ; THETA(1) CL, L/h
(0.69 FIX)   ; THETA(2) exponent of CG on CL
(66.7 FIX)   ; THETA(3) reference CG, mL/min
(23.2 FIX)   ; THETA(4) V1, L
(0.22 FIX)   ; THETA(5) exponent of CG on V1
(0.48 FIX)   ; THETA(6) exponent of ABW on V1
(79.6 FIX)   ; THETA(7) reference weight, kg
(1.05 FIX)   ; THETA(8) Q, L/h
(11.7 FIX)   ; THETA(9) V2, L
(0.2 FIX)   ; THETA(10) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(11) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V1 Q V2 NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_I
