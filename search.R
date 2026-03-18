library(ShortRead)
library(parallel)
library(dplyr)
library(ggplot2)

CPUs <- 50

cluster <- makeCluster(CPUs)

reads <- readFastq('231211_M03249_0006_000000000-L6WWR/merged.assembled.fastq')

# Remove duplicated reads.
reads <- reads[! duplicated(reads@sread)]

system('rm -rf tmp/*')
invisible(parLapply(cluster, split(reads, ntile(1:length(reads), CPUs)), function(x){
  library(ShortRead)
  d <- tempfile(tmpdir = './tmp')
  dir.create(d)
  writeFasta(x, file.path(d, 'seq.fasta'))
  system(paste0('nhmmer --dna --max --tblout ', file.path(d, 'hmm.tbl'), ' rep_cap.hmm ', file.path(d, 'seq.fasta'), ' > ', file.path(d, 'hmm.out')))
  invisible(file.remove('seq.fasta'))
}))

stopCluster(cluster)
closeAllConnections()

bundleAndParseHmmerOutputs <- function(dir){
       o <- bind_rows(lapply(list.files(dir, pattern = 'hmm.tbl', recursive = TRUE, full.names = TRUE),readr::read_table, col_names = FALSE, col_types = NULL, comment = "#", show_col_types = FALSE))
       names(o) <- c('targetName', 'targetAcc', 'queryName', 'queryAcc', 'hmmStart', 'hmmEnd', 'targetStart', 'targetEnd', 'envStart', 'envEnd', 'seqLength', 'strand', 'fullEval', 'fullScore', 'bias', 'desc')
       o <- group_by(o, targetName) %>% dplyr::slice_max(fullScore, n = 1, with_ties = FALSE) %>% ungroup()
     
       o1  <- o[o$strand == '+',]
       o2  <- o[o$strand == '-',]
       
       if(nrow(o2) > 0){
         o2x <- o2
         o2x$targetStart <- o2$targetEnd;   o2x$envStart <- o2$envEnd
         o2x$targetEnd   <- o2$targetStart; o2x$envEnd   <- o2$envStart
         o <- bind_rows(o1, o2x)
         invisible(rm(o2x))
       }
       
       o
}

d <- bundleAndParseHmmerOutputs('tmp')
d$source <- 'merged'
d$alnLen <- d$targetEnd - d$targetStart + 1

d <- mutate(d, safe_evalue = if_else(fullEval < 1e-180, 1e-180, fullEval), log_conf = -log10(safe_evalue))

ppNum <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

ggplot(d, aes(alnLen, log_conf, fill = queryName)) +
  theme_bw() +
  scale_fill_manual(values = c('gold2', 'dodgerblue')) + 
  geom_point(shape = 21, color = 'black', alpha = 0.7) +
  labs(x = 'Alignment length', y = '-log10(evalue)') +
  ggtitle(paste0('Data points: ', ppNum(nrow(d))))

