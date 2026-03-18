library(Biostrings)

# Read in AAV2 reference genome, subset rep and cap genes, write to FASTA and create blastn database 
# Gene boundaries defined in ref genome GenBank file.
# Rep and Cap spliced into alternative forms.
ref <- readDNAStringSet('AAV2.fasta')

rep <- subseq(ref, 321, 2252)
names(rep) <- 'AAV2_Rep'

cap <- subseq(ref, 2203, 4410)
names(cap) <- 'AAV2_Cap'

writeXStringSet(c(rep, cap), 'AAV2_rep_cap.fasta')


# Build a blastn data base using the cononical forms of rep and cap.
system('../bin/makeblastdb -dbtype nucl -in AAV2_rep_cap.fasta -out AAV2_rep_cap')


# Now blast the five ADGENE plasmid sequences against the full Rep and Cap genes
# to identify their boundaries in the plasmid.
system('blastn -db AAV2_rep_cap -query packagingVectors.fasta -dust no -soft_masking false -word_size 6 -outfmt 6 -evalue 0.001 -out rep_cap.blastn')

b <- read.table('rep_cap.blastn', sep = '\t', header = FALSE)
names(b) <- c('qname', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore')
b <- group_by(b, qname, sseqid) %>% slice_max(length, with_ties = FALSE) %>% ungroup() %>% arrange(sseqid)


# For each ADGENE plasmid in packingVectors.fasta, extract the blastn hits against the full genes.
# Note -- Rep has ~99% seq id values while Cap has ~83% seq id with gaps.
p <- readDNAStringSet('packagingVectors.fasta')
o <- lapply(split(b, b$qname), function(x){
       rep <- x[grepl('Rep', x$sseqid),]
       cap <- x[grepl('Cap', x$sseqid),]
  
       repSeq <- subseq(p[names(p) %in% x$qname], rep$qstart, rep$qend)
       names(repSeq) <- paste0(rep$qname, '_rep')
  
       capSeq <- subseq(p[names(p) %in% x$qname], cap$qstart, cap$qend)
       names(capSeq) <- paste0(cap$qname, '_cap')

       list(repSeq, capSeq)
    })


# Collate the Rep and Cap sequences and create FASTA files for each.
repSeqs <- unlist(DNAStringSetList(unlist(lapply(o, '[', 1))))
capSeqs <- unlist(DNAStringSetList(unlist(lapply(o, '[', 2))))

# Drop 112865.112865_cap -- oddly truncated
capSeqs <- capSeqs[names(capSeqs) != '112865.112865_cap']

writeXStringSet(repSeqs, 'repSeqs.fasta', append = FALSE)
writeXStringSet(capSeqs, 'capSeqs.fasta', append = FALSE)

system('mafft --localpair --maxiterate 1000 repSeqs.fasta > repSeqs.alignment.fasta')
system('mafft --localpair --maxiterate 1000 capSeqs.fasta > capSeqs.alignment.fasta')

system('../bin/hmmbuild --dna -n Rep rep.hmm repSeqs.alignment.fasta')
system('../bin/hmmbuild --dna -n Cap cap.hmm capSeqs.alignment.fasta')
system('cat rep.hmm cap.hmm > rep_cap.hmm')

system('rm AAV2_rep_cap.ndb AAV2_rep_cap.nhr AAV2_rep_cap.nin AAV2_rep_cap.njs AAV2_rep_cap.not AAV2_rep_cap.nsq AAV2_rep_cap.ntf AAV2_rep_cap.nto rep_cap.blastn')
