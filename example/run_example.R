## Population predictions (PRED, all random effects zero) of the 25 models for three invented patients.
## Run from the repository folder:  Rscript example/run_example.R
## The example data are invented for illustration and are not study data.
suppressMessages(library(mrgsolve))
d <- read.csv('example/synthetic_data.csv')
files <- sort(list.files('models_mrgsolve', pattern = '\\.mod$'))
out <- do.call(rbind, lapply(files, function(f) {
  mod <- mread(sub('\\.mod$', '', f), project = 'models_mrgsolve', file = f, quiet = TRUE)
  s <- as.data.frame(mrgsim_d(mod, d, carry_out = c('KEY', 'OTYP'), obsonly = TRUE, recsort = 1))
  data.frame(model = sub('\\.mod$', '', f), ID = s$ID, TIME = s$TIME, type = ifelse(s$OTYP == 1, 'peak', 'trough'), PRED = round(s$PRED, 3))
}))
print(reshape(out, idvar = c('ID', 'TIME', 'type'), timevar = 'model', direction = 'wide')[, 1:8], row.names = FALSE)
write.csv(out, 'example/example_predictions.csv', row.names = FALSE)
cat('R', R.version$major, '.', R.version$minor, ' mrgsolve ', as.character(packageVersion('mrgsolve')), '\n', sep = '')
