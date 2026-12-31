# Runs every numbered script in order, each in a new R session
# Start it from the main folder: Rscript code/run_all.R

scripts <- sort(list.files("code", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))

# Without the raw files, the run starts from data/cohort.rds
if (!dir.exists("data/raw")) scripts <- scripts[-1]

for (folder in c("results", "figures")) {
  dir.create(folder, showWarnings = FALSE)
}
for (script in scripts) {
  message("Running ", script)
  status <- system2("Rscript", shQuote(script))
  if (status != 0) stop(script, " did not finish")
}
