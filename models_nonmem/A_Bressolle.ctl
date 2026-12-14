$PROBLEM Model A: Bressolle 1996 -- population predictions, all parameters fixed (Table S3)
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
; arithmetic means converted to lognormal medians: mean / SQRT(1 + CV**2)
TVCL = THETA(1) / SQRT(1 + THETA(2)**2) * 0.06 * CG + (THETA(3) + THETA(4) * HT) / SQRT(1 + THETA(5)**2)
TVV1 = (THETA(6) + THETA(7) * WT) / SQRT(1 + THETA(8)**2)
TVQ  = THETA(9) / SQRT(1 + THETA(10)**2) * TVV1
TVV2 = TVQ / (THETA(11) / SQRT(1 + THETA(12)**2))
CL = TVCL * EXP(ETA(1))
V1 = TVV1 * EXP(ETA(2))
Q  = TVQ
V2 = TVV2
S1 = V1

$ERROR
IPRED = F
W = SQRT(THETA(13)**2 * IPRED**2 + THETA(14)**2)
Y = IPRED + W * EPS(1)

$THETA
(0.3 FIX)   ; THETA(1) renal CL slope on 0.06*CG (arithmetic mean)
(0.467 FIX)   ; THETA(2) CV of renal slope
(-1.74 FIX)   ; THETA(3) non-renal CL intercept, L/h (mean)
(0.0317 FIX)   ; THETA(4) non-renal CL per cm height
(0.397 FIX)   ; THETA(5) CV of non-renal CL
(1.89 FIX)   ; THETA(6) V1 intercept, L (mean)
(0.238 FIX)   ; THETA(7) V1 per kg (mean)
(0.0808 FIX)   ; THETA(8) CV of V1
(0.133 FIX)   ; THETA(9) k12, 1/h (mean)
(0.274 FIX)   ; THETA(10) CV of k12
(0.112 FIX)   ; THETA(11) k21, 1/h (mean)
(0.4 FIX)   ; THETA(12) CV of k21
(0.2 FIX)   ; THETA(13) proportional residual SD (does not affect PRED)
(0.5 FIX)   ; THETA(14) additive residual SD, mg/L (does not affect PRED)

$OMEGA
0 FIX   ; ETA on CL (not used: PRED is at ETA = 0)
0 FIX   ; ETA on V

$SIGMA
1 FIX

$ESTIMATION METHOD=0 MAXEVAL=0 NOABORT
$TABLE ID TIME KEY EVID OTYP FRST BQL DV PRED CL V1 Q V2 NOPRINT ONEHEADER NOAPPEND FORMAT=s1PE18.11 FILE=sdtab_A
