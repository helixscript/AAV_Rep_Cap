library(ShortRead)
library(dplyr)
library(readr)

o <- read_tsv('sampleData.tsv', show_col_types = FALSE)

# Focus only on experimental samples (no controls)
o <- o[grepl('GTSP', o$sample),] 

table(duplicated(o$index1Seq))

# Read in seq data.
I1 <- readFastq('Undetermined_S0_I1_001.fastq.gz')

n <- 1
i <- unique(unlist(lapply(split(o, 1:nrow(o)), function(x){
       message(x$sample, '-', x$replicate, ' ', n ,'/', nrow(o)); n <<- n + 1;
       which(vcountPattern(x$index1Seq, I1@sread, max.mismatch = 1) == 1)
      })))

saveRDS(i, 'i.rds')

R1 <- readFastq('Undetermined_S0_R1_001.fastq.gz')
R2 <- readFastq('Undetermined_S0_R2_001.fastq.gz')

writeFastq(R1[i], 'R1.fastq', compress = FALSE)
writeFastq(R2[i], 'R2.fastq', compress = FALSE)

system('pear -f R1.fastq -r R2.fastq -o merged -p 0.001 -v 30 -j 30')
