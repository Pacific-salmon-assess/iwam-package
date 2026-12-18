# metaDigitize R for digitizing SR figures into SR data (no timeseries)

# install.packages("devtools")
library(devtools)
# devtools::install_github("daniel1noble/metaDigitise")
library(metaDigitise)

digiklamath <- metaDigitise(dir = "~/GitHub/iwam-package/DataIn/", summary = FALSE) # ("DataIn/")
digikarluk <- metaDigitise(dir = "~/GitHub/iwam-package/DataIn/", summary = FALSE) # ("DataIn/")
	# Once processed - can import from file
	# Processing depends on personal subjective clicks - vectorized PDFs are recommended

# Check Name, Stocknumber, and Stream-type
klamath_sr <- data.frame(
	Name = "Klamath",
	Stocknumber = 38, # CHECK
	Yr = 1:nrow(digiklamath),
	Rec = digiklamath$y * 1000,
	Sp = digiklamath$x * 1000,
	Stream = 1, # CHECK
	yr_num = 0:(nrow(digiklamath) - 1)
)

karluk_sr <- data.frame(
	Name = "Karluk",
	Stocknumber = 39, # CHECK
	Yr = 1:nrow(digikarluk),
	Rec = digikarluk$y * 1000,
	Sp = digikarluk$x * 1000,
	Stream = 0, # CHECK
	yr_num = 0:(nrow(digikarluk) - 1)
)

# save as csv
write.csv(klamath_sr, here::here("DataOut/Klamath_Chinook_SR.csv"), row.names = FALSE)
write.csv(karluk_sr, here::here("DataOut/Karluk_Chinook_SR.csv"), row.names = FALSE)