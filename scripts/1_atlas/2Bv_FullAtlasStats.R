library(dplyr)
library(stringr)

md <- seuAtlasFull@meta.data

# One row per sample, parse sex/age from the "-M71-" style token
samples <- md %>%
  distinct(orig.ident) %>%
  mutate(
    token = str_match(orig.ident, "^[^-]+-[^-]+-([^-]+)-")[, 2],   # 3rd field, e.g. "M71" or "FNA"
    sex   = toupper(substr(token, 1, 1)),
    age   = suppressWarnings(as.numeric(substr(token, 2, nchar(token))))
  )

# Number of samples
n_distinct(samples$orig.ident)

# Age range (and how many samples lack a parsable age)
range(samples$age, na.rm = TRUE)
sum(is.na(samples$age))

# Male / female counts (per sample)
table(samples$sex, useNA = "ifany")

# Cells: ctrl vs everything else
table(ifelse(md$disease == "ctrl", "ctrl", "disease"), useNA = "ifany")
