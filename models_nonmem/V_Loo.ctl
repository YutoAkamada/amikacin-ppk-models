$PROBLEM Model V: Loo 2026 -- population predictions, all parameters fixed (Table S3)
; Equations from Table S3 (Supplemental Digital Content 1). Nothing is estimated (MAXEVAL=0).
; Units: CL and Q L/h, volumes L; AGE y, WT kg, HT cm, SCR mg/dL (enzymatic), ALB g/dL; SEX 1 = male.
; Data: each record is preceded by an EVID=2 record carrying the covariates of the previous record, so
; that the interval up to a record uses the previous covariates and the record itself uses its own.
$INPUT ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS
$DATA ../data/amk_nonmem.csv IGNORE=@
$SUBROUTINES ADVAN1 TRANS2

$PK
IBWD = 45.5 + 2.3 * (HT / 2.54 - 60)               ; Devine IBW, kg
IF (SEX.EQ.1) IBWD = 50 + 2.3 * (HT / 2.54 - 60)
FSEX = 0.85
IF (SEX.EQ.1) FSEX = 1
ABW = WT
IF (WT.GT.IBWD) ABW = IBWD + 0.4 * (WT - IBWD)        ; Bauer
CRCL = (140 - AGE) * ABW / (72 * SCR) * FSEX               ; CG with ABW
TVCL = THETA(1) * (CRCL / THETA(3))**THETA(2) * (ALB * 10 / THETA(5))**THETA(4)     ; albumin g/dL -> g/L
TVV  = THETA(6) * (ABW / THETA(8))**THETA(7)
CL = TVCL * EXP(ETA(1))
V  = TVV  * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
W = SQRT(THETA(9)**2 * IPRED**2 + THETA(10)**2)
Y = IPRED + W * EPS(1)

$THETA
(5.3 FIX)   ; THETA(1) CL, L/h
(0.59 FIX)   ; THETA(2) exponent of CrCl
(103 FIX)   ; THETA(3) reference CrCl
(0.4 FIX)   ; THETA(4) exponent of albumin
(28 FIX)   ; THETA(5) reference albumin, g/L
(18.8 FIX)   ; THETA(6) V, L
(0.73 FIX)   ; THETA(7) exponent of ABW
(60 FIX)   ; THETA(8) reference ABW, kg
(0.2 FIX)   ; THETA(9) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(10) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_V
