### Load necessary packages and functions

source("functions.R")
init()
load("inputData/species_map.rda")

### Analysis of COFRADIC data

## Create folders

suppressWarnings(dir.create("outputData"))
suppressWarnings(dir.create("outputData/cofradic"))
suppressWarnings(dir.create("outputData/cofradic/yeast"))
suppressWarnings(dir.create("outputData/cofradic/human"))
suppressWarnings(dir.create("outputData/cofradic/yeast/NATs"))

## Load and rearrange data

# Yeast
# Van Damme 2014: NatA
taby1 = read.table("inputData/tables_cofradic/van_damme_2014_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
taby1 = taby1[, c("accession", "start", "end", "P1.1", "P2", "sequence", "yNatA.Natter.corr", "yNatAd.Natter.corr", "hNatA.Natter.corr", "hNatAS37P.Natter.corr")]
colnames(taby1)[c(4,7:10)] = c("P1", "acwt", "yNatAd", "hNatA", "hNatAS37P")
others1 = taby1[which(!taby1[,"start"] %in% c("1", "2")),]
taby1 = taby1[which(taby1[,"start"] %in% c("1", "2")),]
taby1 = arrange_perc(taby1, 7:10)
# Van Damme 2012: NatB
taby2 = read.table("inputData/tables_cofradic/van_damme_2012_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
taby2 = taby2[, c("accession", "start", "end", "sequence", "yNatB", "yNatBd", "hNatB")]
taby2 = cbind(taby2[,1:4], P1=substr(taby2[,"sequence"], 1, 1), P2=substr(taby2[,"sequence"], 2, 2), taby2[,5:7])
colnames(taby2)[7] = "acwt"
others2 = taby2[which(!taby2[,"start"] %in% c("1", "2")),]
taby2 = taby2[which(taby2[,"start"] %in% c("1", "2")),]
taby2 = arrange_perc(taby2, 7:9)
# Van Damme 2015: NatE
taby3 = read.table("inputData/tables_cofradic/van_damme_2015_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
taby3 = taby3[,c(1:4, 15:17)]
taby3 = cbind(taby3[,1:4], P1=substr(taby3[,"sequence"], 1, 1), P2=substr(taby3[,"sequence"], 2, 2), taby3[,5:7])
colnames(taby3)[7:9] = c("acwt", "yNatEd", "hNatE")
taby3 = taby3[which(taby3[,"start"] %in% c("1", "2")),]
taby3 = arrange_perc(taby3, 7:9)
# Van Damme 2023: NatC
taby4 = read.table("inputData/tables_cofradic/van_damme_2023.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
taby4 = taby4[,c("accession", "sequence", "Start", "P1", "P2", "WT..TL.", "naa30...TL.", "naa30..hNAA30...TL.")]
colnames(taby4)[c(3,6:8)] = c("start", "acwt", "yNatCd", "hNatC")
others4 = taby4[which(!taby4[,"start"] %in% c("1", "2")),]
taby4 = taby4[which(taby4[,"start"] %in% c("1", "2")),]
taby4 = arrange_perc(taby4, 6:8)
# Van Damme 2011: NatF
taby5 = read.table("inputData/tables_cofradic/van_damme_2011_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
taby5 = cbind(taby5[,c("accession", "sequence", "start")], P1=substr(taby5[,"AA.1.2"], 1, 1), P2=substr(taby5[,"AA.1.2"], 2, 2), acwt=taby5[,"avg...Ac.control"], hNaa60p=taby5[,"avg..Ac..hNaa60p.yeast"])
taby5 = taby5[which(taby5[,"start"] %in% c("1", "2")),]
taby5 = arrange_perc(taby5, 6:7)

# Human
# Myklebust 2015: NatA
tabh1 = read.table("inputData/tables_cofradic/myklebust_2015_tableS6.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
tabh1 = tabh1[,c("Accession", "Start", "End", "Sequence", "P1.", "P2.", "WT.1", "S37P.1")]
colnames(tabh1) = c("accession", "start", "end", "sequence", "P1", "P2", "acwt", "S37P")
hothers1 = tabh1[which(!tabh1[,"start"] %in% c("1", "2")),]
tabh1 = tabh1[which(tabh1[,"start"] %in% c("1", "2")),]
tabh1 = arrange_perc(tabh1, 7:8)
# Van Damme 2012: NatB
tabh2 = read.table("inputData/tables_cofradic/van_damme_2012_tableS3.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
tabh2 = tabh2[,c("accession", "end", "sequence", "ac.si.control", "ac.si.natb")]
colnames(tabh2)[4] = "acwt"
start = sapply(1:nrow(tabh2), function(x)(as.numeric(tabh2[x,"end"]) - nchar(tabh2[x, "sequence"])) + 1)
tabh2 = cbind(tabh2, start)
hothers2 = tabh2[which(!tabh2[,"start"] %in% c("1", "2")),]
hothers2 = cbind(hothers2, P1=substr(hothers2[,"sequence"], 1, 1), P2=substr(hothers2[,"sequence"], 2, 2))
tabh2 = tabh2[which(tabh2[,"start"] %in% c("1", "2")),]
tabh2 = arrange_perc(tabh2, 4:5)
tabh2 = cbind(tabh2, P1=substr(tabh2[,"sequence"], 1, 1), P2=substr(tabh2[,"sequence"], 2, 2))
# Van Damme 2016: NatC
tabh3 = read.table("inputData/tables_cofradic/van_damme_2016_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
tabh3 = tabh3[,c(9, 3:5, 7:8, 13, 12)]
colnames(tabh3) = c("accession", "P1", "P2", "sequence", "start", "end", "acwt", "ac.si.naa30")
hothers3 = tabh3[which(!tabh3[,"start"] %in% c("1", "2")),]
tabh3 = tabh3[which(tabh3[,"start"] %in% c("1", "2")),]
tabh3 = arrange_perc(tabh3, 7:8)
# Van Damme 2011: NatF
tabh4 = read.table("inputData/tables_cofradic/van_damme_2011_tableS2.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
tabh4 = cbind(tabh4[,c("accession", "sequence", "start")], P1=substr(tabh4[,"sequence"], 1, 1), P2=substr(tabh4[,"sequence"], 2, 2), acwt=tabh4[,"X..Ac.control"])
hothers4 = tabh4[which(!tabh4[,"start"] %in% c("1", "2")),]
tabh4 = tabh4[which(tabh4[,"start"] %in% c("1", "2")),]
tabh4 = arrange_perc(tabh4, 6)
# Varland 2023: NatC
tabh5 = read.table("inputData/tables_cofradic/varland_2023_tableS1.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
tabh5 = cbind(accession=tabh5[,"Accession"], start=tabh5[,"Start"], sequence=tabh5[,"Peptide"], P1=substr(tabh5[,"Peptide"], 1, 1), P2=substr(tabh5[,"Peptide"], 2, 2), acwt=tabh5[,"WT.Median"], Naa30KO=tabh5[,"NAA30.Median"], Naa35KO=tabh5[,"NAA35.Median"], Naa38KO=tabh5[,"Naa38.Median"])
tabh5 = tabh5[which(tabh5[,"start"] %in% c("1", "2")),]
tabh5 = arrange_perc(tabh5, 6:9)

## Combine data and change proteins names to get valid and current uniprot ids

# Yeast
completeTaby = combine_data("sac", myListTab=list(taby1,taby2,taby3,taby4,taby5), fileName="outputData/cofradic/yeast/1_all", loc="inputData")
yeastCount = count_newProteins("sac", listTab=list(taby5, taby2, taby1, taby3, taby4), loc="inputData")
yeastBoth = count_bothForms(completeTaby, fileName="outputData/cofradic/yeast/1_countBothForms")

# Human
completeTabh = combine_data("hom", myListTab=list(tabh1,tabh2,tabh3,tabh4,tabh5), fileName="outputData/cofradic/human/1_all", loc="inputData")
humanCount = count_newProteins("hom", listTab=list(tabh4, tabh2, tabh1, tabh3, tabh5), loc="inputData")
humanBoth = count_bothForms(completeTabh, fileName="outputData/cofradic/human/1_countBothForms")

# Keep proteins counts
write.table(as.matrix(rbind(yeastCount, humanCount)), "outputData/cofradic/count_datasets.txt", sep="\t", quote=F, row.names=T, col.names=NA)

## Find potential alt starts = proteins starting between pos1 and pos50

# Yeast
others1 = others1[,colnames(others1)[c(1:2, 4:7)]]
others2 = others2[,colnames(others1)]
others4 = others4[,colnames(others1)]
othersCof = rbind(others1, others2, others4)
othersCof = change_names("sac", othersCof, "inputData"); othersCof[,6] = gsub(",", ".", othersCof[,6]); othersCof[,6] = sapply(othersCof[,6], function(x)ifelse(endsWith(x, "%"), substr(x, 1, nchar(x)-1), x)); othersCof[,6] = suppressWarnings(as.numeric(othersCof[,6]))
rownames(othersCof) = NULL
othersCof = as.data.frame(othersCof)
othersCof = unique(othersCof)
means = aggregate(acwt ~ sequence, data = othersCof, FUN = mean)
othersCofCor = t(sapply(means[,"sequence"], function(x)othersCof[othersCof[,"sequence"]==x,][1,]))
othersCofCor[,"acwt"] = means[,"acwt"]
othersCof = as.data.frame(apply(othersCofCor, 2, unlist))
othersCof[,"start"] = as.numeric(othersCof[,"start"])
altStartsCof = othersCof[as.numeric(othersCof[,"start"]) <= 50 & !is.na(othersCof[,"accession"]) & as.character(othersCof[,"accession"])!="" & as.numeric(othersCof[,"acwt"])>=10,]
# For NatA
seqs = readAAStringSet("inputData/up000002311.fasta")
names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
forNatA = altStartsCof[which(altStartsCof[,"P1"] %in% c("S", "T", "A", "G", "V") & altStartsCof[,"acwt"]>=10),c("accession", "start", "P1")]; forNatA[,"start"] = as.numeric(forNatA[,"start"])
beforePos = sapply(1:nrow(forNatA), function(x)substr(as.character(seqs[forNatA[x,"accession"]]), forNatA[x,"start"]-1, forNatA[x,"start"]-1))
altNatA = altStartsCof[which(altStartsCof[,"P1"] %in% c("S", "T", "A", "G", "V") & altStartsCof[,"acwt"]>=10), ]
altNatA = altNatA[beforePos=="M",]
# For NatB and NatC
altNatB = altStartsCof[which(altStartsCof[,"P1"]=="M" & altStartsCof[,"P2"] %in% c("D", "E", "N", "Q", "H") & altStartsCof[,"acwt"]>=10),]
more = completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ", "MH") & completeTaby[,"start"]==2 & completeTaby[,"acwt"]>=10),]
altNatB = rbind(altNatB, more)
altNatC = altStartsCof[which(altStartsCof[,"P1"]=="M" & altStartsCof[,"P2"] %in% c("L", "F", "I", "Y", "K", "M") & altStartsCof[,"acwt"]>=10),]
more = completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("ML", "MF", "MY", "MI", "MK", "MM") & completeTaby[,"start"]==2 & completeTaby[,"acwt"]>=10),]
altNatC = rbind(altNatC, more)

# Human
hothers1 = hothers1[,c("accession", "sequence", "start", "P1", "P2", "acwt")]
hothers2 = hothers2[,colnames(hothers1)]; hothers3 = hothers3[,colnames(hothers1)]; hothers4 = hothers4[,colnames(hothers1)]
hothersCof = rbind(hothers1, hothers2, hothers3, hothers4)
hothersCof = change_names("Hom", hothersCof, "inputData"); hothersCof[,"acwt"] = gsub(",", ".", hothersCof[,"acwt"]); hothersCof[,"acwt"] = sapply(hothersCof[,"acwt"], function(x)ifelse(endsWith(x, "%"), substr(x, 1, nchar(x)-1), x)); hothersCof[,"acwt"] = suppressWarnings(as.numeric(hothersCof[,"acwt"]))
hothersCof = hothersCof[which(!is.na(hothersCof[,"acwt"])),] # Keep only peptides for which ac was measured
rownames(hothersCof) = NULL
hothersCof = as.data.frame(hothersCof)
hothersCof = unique(hothersCof)
means = aggregate(acwt ~ sequence, data = hothersCof, FUN = mean)
hothersCofCor = t(sapply(means[,"sequence"], function(x)hothersCof[hothersCof[,"sequence"]==x,][1,]))
hothersCofCor[,"acwt"] = means[,"acwt"]
hothersCof = as.data.frame(apply(hothersCofCor, 2, unlist))
hothersCof[,"start"] = as.numeric(hothersCof[,"start"])
altStartsCof = hothersCof[which(as.numeric(hothersCof[,"start"])<=50 & hothersCof[,"accession"] != ""),]
seqs = readAAStringSet("inputData/up000005640.fasta")
names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
# For NatA
forNatA = altStartsCof[which(altStartsCof[,"P1"] %in% c("S", "T", "A", "G", "V") & altStartsCof[,"acwt"]>=10),c("accession", "start", "P1")]; forNatA[,"start"] = as.numeric(forNatA[,"start"])
beforePos = sapply(1:nrow(forNatA), function(x)substr(as.character(seqs[forNatA[x,"accession"]]), forNatA[x,"start"]-1, forNatA[x,"start"]-1))
haltNatA = altStartsCof[which(altStartsCof[,"P1"] %in% c("S", "T", "A", "G", "V") & altStartsCof[,"acwt"]>=10), ]
haltNatA = haltNatA[beforePos=="M",]
# For NatB and NatC
haltNatB = altStartsCof[which(altStartsCof[,"P1"]=="M" & altStartsCof[,"P2"] %in% c("D", "E", "N", "Q", "H") & altStartsCof[,"acwt"]>=10),]
more = completeTabh[which(substr(completeTabh[,"sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ", "MH") & completeTabh[,"start"]==2 & completeTabh[,"acwt"]>=10),]
haltNatB = rbind(haltNatB, more)
haltNatC = altStartsCof[which(altStartsCof[,"P1"]=="M" & altStartsCof[,"P2"] %in% c("L", "F", "I", "Y", "K") & altStartsCof[,"acwt"]>=10),]
more = completeTabh[which(substr(completeTabh[,"sequence"], 1, 2) %in% c("MF", "ML", "MM", "MI", "MY", "MK") & completeTabh[,"start"]==2 & completeTabh[,"acwt"]>=10),]
haltNatC = rbind(haltNatC, more)
haltNatCEF = altStartsCof[which(altStartsCof[,"P1"]=="M" & altStartsCof[,"P2"] %in% c("S", "T", "G", "V", "C", "P", "A") & altStartsCof[,"acwt"]>=10),]

## Comparison of proportions of amino acids at position 2 in cofradic data and in the proteome and study of N-terminal processing

# Yeast
# Position 2 comparison
taby = cofradic_to_proteome("sac", tab=completeTaby, fileName="outputData/cofradic/yeast/2_compareToProteome", loc="inputData")
# Processing
show_detailedNacetylome(completeTaby, partial=90, fileName="outputData/cofradic/yeast/3")
tab = create_recapTable("sac", filterTr=T, completeTaby, "acwt", partial=90, fileName="outputData/cofradic/yeast/3_recap_allData", loc="inputData")
# NATs deletions
show_natDeletion(taby1, "acwt", "yNatAd", fileName="outputData/cofradic/yeast/NatA")
nter1 = show_targets(completeTaby, taby1, "acwt", "yNatAd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/NatA")
show_natDeletion(taby2, "acwt", "yNatBd", fileName="outputData/cofradic/yeast/NatB")
nter2 = show_targets(completeTaby, taby2, "acwt", "yNatBd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/NatB")
show_natDeletion(taby3, "acwt", "yNatEd", fileName="outputData/cofradic/yeast/NatE")
nter3 = show_targets(completeTaby, taby3, "acwt", "yNatEd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/NatE")
show_natDeletion(taby4, "acwt", "yNatCd", fileName="outputData/cofradic/yeast/NatC")
nter4 = show_targets(completeTaby, taby4, "acwt", "yNatCd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/NatC")
# Ectopic expression of human NAT in yeast
show_natDeletion(taby1, "hNatA", "yNatAd", fileName="outputData/cofradic/yeast/hNatA")
nter1Ecto = show_targets(completeTaby, taby1, "hNatA", "yNatAd", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/hNatA")
show_natDeletion(taby2, "hNatB", "yNatBd", fileName="outputData/cofradic/yeast/hNatB")
nter2Ecto = show_targets(completeTaby, taby2, "hNatB", "yNatBd", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/hNatB")
show_natDeletion(taby3, "hNatE", "yNatEd", fileName="outputData/cofradic/yeast/hNatE")
nter3Ecto = show_targets(completeTaby, taby3, "hNatE", "yNatEd", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/hNatE")
show_ectopicAc(completeTaby, taby3, "hNatE", "yNatEd", thresh=2, threshAc=10, fileName="outputData/cofradic/yeast/hNatE")
show_natDeletion(taby4, "hNatC", "yNatCd", fileName="outputData/cofradic/yeast/hNatC")
nter4Ecto = show_targets(completeTaby, taby4, "hNatC", "yNatCd", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/hNatC")
show_natDeletion(taby5, "hNaa60p", "acwt", fileName="outputData/cofradic/yeast/hNatF")
nter5Ecto = show_targets(completeTaby, taby5, "hNaa60p", "acwt", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/yeast/hNatF")
show_ectopicAc(completeTaby, taby5, "hNaa60p", "acwt", thresh=2, threshAc=10, fileName="outputData/cofradic/yeast/hNatF")
# Treat other N-ters
myNters = unique(c(nter1, nter2, nter4))
ntersToTreat = rownames(tab[which(!rownames(tab) %in% myNters & tab[,"nbCofradic"]!=0),])
ntersToTreat = ntersToTreat[ntersToTreat != "M"]
treat_otherNter(completeTaby, c("P", "C", "MT", "MP", "MA", "MG"), ntersWhite=NULL, nat="othersYeast", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/otherNters")
treat_otherNter(completeTaby, c("MA", "MS", "MT", "MV", "MP", "MG"), ntersWhite=NULL, nat=NULL, threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/nonCanonical")

# Human
# Position 2 comparison
tabh = cofradic_to_proteome("hom", tab=completeTabh, fileName="outputData/cofradic/human/2_compareToProteome", loc="inputData")
# Processing
show_detailedNacetylome(completeTabh, partial=90, fileName="outputData/cofradic/human/3")
tab = create_recapTable("hom", filterTr=T, completeTabh, "acwt", partial=90, fileName="outputData/cofradic/human/3_recap_allData", loc="inputData")
# NATs deletions
show_natDeletion(tabh1, "acwt", "S37P", fileName="outputData/cofradic/human/NatA")
nterh1 = show_targets(completeTabh, tabh1, "acwt", "S37P", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/human/NatA")
nterH1 = show_targets_humanInYeast(completeTabh, tabh1, "acwt", "S37P", taby1, "hNatA", "yNatAd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/human/NatA")
show_natDeletion(tabh2, "acwt", "ac.si.natb", fileName="outputData/cofradic/human/NatB")
nterH2 = show_targets_humanInYeast(completeTabh, tabh2, "acwt", "ac.si.natb", taby2, "hNatB", "yNatBd", thresh=2, threshAc=10, partial=90, rm1=T, errorBars=T, fileName="outputData/cofradic/human/NatB")
show_natDeletion(tabh3, "acwt", "ac.si.naa30", fileName="outputData/cofradic/human/NatC")
nterh3 = show_targets(completeTabh, tabh3, "acwt", "ac.si.naa30", ectopic=T, thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/human/NatC")
nterH3 = show_targets_humanInYeast(completeTabh, tabh3, "acwt", "ac.si.naa30", taby4, "hNatC", "yNatCd", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/human/NatC")
show_natDeletion(tabh5, "acwt", "Naa30KO", fileName="outputData/cofradic/human/NatC_crispR")
nterH4 = show_targets(completeTabh, tabh5, "acwt", "Naa30KO", thresh=2, threshAc=10, partial=90, errorBars=T, fileName="outputData/cofradic/human/NatC_crispR")
# Treat other N-ters
myNters = unique(c(nterH1, nterH2, nterH3))
ntersToTreat = rownames(tab[which(!rownames(tab) %in% myNters & tab[,"nbCofradic"]!=0),])
ntersToTreat = ntersToTreat[ntersToTreat != "M"]
treat_otherNter(completeTabh, ntersToTreat, threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/human/otherNters")
treat_otherNter(completeTabh, c("P", "C", "MT", "MP", "MA", "MG", "MC"), ntersWhite=NULL, nat="othersHuman", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/human/otherNters")
treat_otherNter(completeTabh, c("MA", "MS", "MT", "MV", "MP", "MG", "MC"), threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/human/nonCanonical")

# Ectopic expression of human NATs in yeast
# hNatE
tabE = taby3[which(!is.na(taby3[,"hNatE"]) & !is.na(taby3[,"yNatEd"])),]
tabE = cbind(tabE, logratio=log2(tabE[,"hNatE"] / tabE[,"yNatEd"]))
targetsE = tabE[which(tabE[,"logratio"]>=2 & tabE[,"hNatE"]>=10),]
nterNatE = unique(sapply(1:nrow(targetsE), function(x)ifelse(targetsE[x,"start"]==1, substr(targetsE[x,"sequence"],1,2), substr(targetsE[x,"sequence"],1,1))))
# NatF
tabF = taby5[which(!is.na(taby5[,"hNaa60p"]) & !is.na(taby5[,"acwt"])),]
tabF = cbind(tabF, logratio=log2(tabF[,"hNaa60p"] / tabF[,"acwt"]))
targetsF = tabF[which(tabF[,"logratio"]>=2 & tabF[,"hNaa60p"]>=10),]
nterNatF = unique(sapply(1:nrow(targetsF), function(x)ifelse(targetsF[x,"start"]==1, substr(targetsF[x,"sequence"],1,2), substr(targetsF[x,"sequence"],1,1))))
nter = unique(c(nterNatE, nterNatF))
subTab = completeTaby[which(substr(completeTaby[,"sequence"], 1, unique(nchar(nter))) %in% nter & completeTaby[,"start"] == 1),]
total = c()
complete = c()
for(i in nter){
  complete[i] = nrow(completeTaby[which(startsWith(completeTaby[,"sequence"], i) & completeTaby[,"start"]=="1" & completeTaby[,"acwt"]>=90),])
  total[i] = nrow(completeTaby[which(startsWith(completeTaby[,"sequence"], i) & completeTaby[,"start"]=="1"),])
}
perc = complete/total
myOrder = names(perc)[order(perc, decreasing=T)]
myOrder = c("MQ", "MF", "MY", "ML", "MM", "MI", "MK", "MT", "MS", "MA", "MV")
onlyTargetsE = subTab[which(subTab[,"sequence"] %in% targetsE[,"sequence"]),]
onlyTargetsE[,"acwt"] = sapply(onlyTargetsE[,"sequence"], function(x)targetsE[which(targetsE[,"sequence"]==x), "hNatE"])
onlyTargetsF = subTab[which(subTab[,"sequence"] %in% targetsF[,"sequence"]),]
onlyTargetsF[,"acwt"] = sapply(onlyTargetsF[,"sequence"], function(x)targetsF[which(targetsF[,"sequence"]==x), "hNaa60p"])
subTab = subTab[which(!subTab[,"sequence"] %in% unique(c(onlyTargetsE[,"sequence"], onlyTargetsF[,"sequence"]))),]
# Data to trace the graph
toPlot = as.data.frame(cbind(nter=substr(subTab[,"sequence"], 1, 2), ac=subTab[,"acwt"], color=rep("#000000", times=nrow(subTab))))
toPlot2 = as.data.frame(cbind(nter=substr(onlyTargetsE[,"sequence"], 1, 2), ac=onlyTargetsE[,"acwt"], color=rep("#FF3300", times=nrow(onlyTargetsE))))
toPlot3 = as.data.frame(cbind(nter=substr(onlyTargetsF[,"sequence"], 1, 2), ac=onlyTargetsF[,"acwt"], color=rep("#FFD966", times=nrow(onlyTargetsF))))
combined = rbind(toPlot, toPlot2, toPlot3)
combined[,"ac"] = as.numeric(combined[,"ac"])
combined[,"nter"] = factor(combined[,"nter"], levels=rev(myOrder))
combined[,"color"] = factor(combined[,"color"], levels=c("#000000", "#FF3300", "#FFD966"))
# Graphic
p = ggplot(combined, aes(x = ac, y = nter, group = nter)) +
geom_density_ridges(bandwidth=8) +
geom_density_ridges(bandwidth=8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size=1.5) +
scale_fill_manual(values = c("#000000", "#FF3300", "#FFD966")) +
scale_discrete_manual(aesthetics = "point_color", values = c("#000000", "#FF3300", "#FFD966")) +
scale_discrete_manual(aesthetics = "point_fill", values = c("#000000", "#FF3300", "#FFD966")) +
scale_x_continuous(limits=c(-10, 110), breaks=c(0,50,100)) +
geom_vline(xintercept = 10, linetype = "solid", color = "black", alpha=0) +
geom_vline(xintercept = 90, linetype = "solid", color = "black", alpha=0) +
theme_ridges() +  theme(legend.position = "none") +
# labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
png("outputData/cofradic/yeast/ridge_line_plot_hNatE_hNatF.png", height=500, width=500)
print(p)
dev.off()
# Graphic
p = ggplot(combined, aes(x = ac, y = nter, group = nter)) +
geom_density_ridges(bandwidth=8) +
geom_density_ridges(bandwidth=8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size=1.5) +
scale_fill_manual(values = c("#000000", "#FF3300", "#FFD966")) +
scale_discrete_manual(aesthetics = "point_color", values = c("#000000", "#FF3300", "#FFD966")) +
scale_discrete_manual(aesthetics = "point_fill", values = c("#000000", "#FF3300", "#FFD966")) +
scale_x_continuous(limits=c(-10, 110), breaks=c(0,50,100)) +
geom_vline(xintercept = 10, linetype = "solid", color = "black") +
geom_vline(xintercept = 90, linetype = "solid", color = "black") +
theme_ridges() + theme(legend.position = "none") +
# labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
png("outputData/cofradic/yeast/ridge_line_plot_hNatE_hNatF_thresh.png", height=500, width=500)
print(p)
dev.off()

# Ridgeline plots according to N-ter
treat_otherNter(completeTaby, c("S", "T", "A", "G"), ntersWhite="V", nat="NatA", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/NatA")
treat_otherNter(completeTabh, c("S", "T", "A", "G", "V"), ntersWhite=NULL, nat="NatA", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/hNatA")
treat_otherNter(completeTaby, c("MD", "ME", "MN", "MQ", "MH"), ntersWhite=NULL, nat="NatB", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/NatB")
treat_otherNter(completeTabh, c("MD", "ME", "MN", "MQ"), ntersWhite="MH", nat="NatB", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/hNatB")
treat_otherNter(completeTaby, c("MF", "MY", "ML", "MM", "MI", "MK", "MS", "MV"), ntersWhite=NULL, nat="NatC", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/NatC")
treat_otherNter(completeTabh, c("MF", "MY", "ML", "MM", "MI", "MK"), ntersWhite=c("MS", "MV"), nat="NatC", threshAc=10, partial=90, errorBars=T, title=NULL, fileName="outputData/cofradic/yeast/NATs/hNatC")

## Define NATs targets

# Yeast
natAcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 1) %in% c("S", "A", "T", "G", "V") & completeTaby[,"acwt"]>=10), "accession"])
natBcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ", "MH") & completeTaby[,"acwt"]>=10 & completeTaby[,"start"]==1), "accession"])
natCcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MF", "ML", "MI", "MY", "MK", "MM", "MS", "MV") & completeTaby[,"acwt"]>=10), "accession"])

### Analysis of sel-TRAP data

## Create folder

suppressWarnings(dir.create("outputData/seltrap"))
suppressWarnings(dir.create("outputData/seltrap_vs_cofradic"))
suppressWarnings(dir.create("outputData/sup_data"))

## Read data

# Read
seltrap = read.table("inputData/tables_seltrap/seltrap_data.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
for(i in 7:34) seltrap[,i] = as.numeric(seltrap[,i])
suppressWarnings(dir.create("outputData/selTRAP"))
# Add columns to indicate if targets
tab = c()
enzymes = c("Map1", "Map2", "Ard1", "Nat3", "Mak3")
for(i in enzymes){
  means = paste("Mean.", i, sep="")
  limma = paste(i, ".limma", sep="")
  targets = ifelse(seltrap[,means]>=0.8 & seltrap[,limma]=="yes", "yes", "no")
  tab = cbind(tab, targets)
}
colnames(tab) = paste(enzymes, ".enriched", sep="")
# Add a column indicating belonging to the GO mitochondrion
data = treat_data("sac", loc="inputData")
mito = getGenesInGo("sac", data, "mitochondrion")
inMitoGo = ifelse(seltrap[,"uniprot"] %in% mito, "yes", "no")
seltrap = cbind(seltrap, tab, inMitoGo)
write.table(seltrap, "outputData/seltrap/seltrap_data.txt", sep="\t", quote=F, row.names=F, col.names=T)

# sel-TRAP targets
natAst = seltrap[which(seltrap[,"Mean.Ard1"]>=0.8 & seltrap[,"Ard1.limma"]=="yes"), "uniprot"]
natAstClean = seltrap[which(seltrap[,"Mean.Ard1"]>=0.8 & seltrap[,"Ard1.limma"]=="yes" & seltrap[,"n2"] %in% c("S","T","A","G","V")),"uniprot"]
natBst = seltrap[which(seltrap[,"Mean.Nat3"]>=0.8 & seltrap[,"Nat3.limma"]=="yes"), "uniprot"]
natBstClean = seltrap[which(seltrap[,"Mean.Nat3"]>=0.8 & seltrap[,"Nat3.limma"]=="yes" & seltrap[,"n2"] %in% c("D","E","N","Q","H")),"uniprot"]
natCst = seltrap[which(seltrap[,"Mean.Mak3"]>=0.8 & seltrap[,"Mak3.limma"]=="yes"), "uniprot"]
natCstClean = seltrap[which(seltrap[,"Mean.Mak3"]>=0.8 & seltrap[,"Mak3.limma"]=="yes" & seltrap[,"n2"] %in% c("F","L","I","Y","K","M","Q","W","H")),"uniprot"]

## Sel-TRAP analyses

# Count targets and overlap between them
tabCount = rbind(
  NATs = c("Ard1", "Nat3", "Mak3"),
  tot = c(length(natAst), length(natBst), length(natCst)), 
  cleaned = c(length(natAstClean), length(natBstClean), length(natCstClean)), 
  overlap_NATs = c("Ard1_Nat3", "Ard1_Mak3", "Nat3_Mak3"),
  overlap = c(length(intersect(natAst, natBst)), length(intersect(natAst, natCst)), length(intersect(natBst, natCst))),
  overlap_prot = c(paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natAst, natBst)), "geneNames"], collapse=" "), paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natAst, natCst)), "geneNames"], collapse=" "), paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natBst, natCst)), "geneNames"], collapse=" ")),
  overlap_cleaned = c(length(intersect(natAstClean, natBstClean)), length(intersect(natAstClean, natCstClean)), length(intersect(natBstClean, natCstClean))),
  overlap_prot = c(paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natAstClean, natBstClean)), "geneNames"], collapse=" "), paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natAstClean, natCstClean)), "geneNames"], collapse=" "), paste(seltrap[which(seltrap[,"uniprot"] %in% intersect(natBstClean, natCstClean)), "geneNames"], collapse=" "))
)
write.table(tabCount, "outputData/seltrap/seltrap_count_overlap.txt", sep="\t", quote=F, col.names=NA, row.names=T)

# Dot plots showing enrichment
png("outputData/seltrap/DotPlots.png", height=500, width=800)
par(mfrow=c(2,3), las=1)
for(i in c("Ard1", "Nat3", "Mak3")){
  myCol = paste("Mean.", i, sep="")
  limma = paste(i, ".limma", sep="")
  ind = which(seltrap[,myCol]>=0.8 & seltrap[,limma]=="yes", arr.ind=T)
  plot(seltrap[,"Mean.Rpl16"], seltrap[,myCol], main=i, xlim=c(min(seltrap[,"Mean.Rpl16"], na.rm=T), max(seltrap[,"Mean.Rpl16"], na.rm=T)), ylim=c(-4.5, 6.5), type="p", pch=16)
  points(seltrap[ind,"Mean.Rpl16"], seltrap[ind,myCol], type="p", pch=16, col="red")
  abline(h=0, v=0)
  abline(h=0.8, lty=3)
}
ind = which(seltrap[,"Mean.Nat3"]>=0.8 | seltrap[,"Mean.Ard1"]>=0.8, arr.ind=T)
plot(seltrap[,"Mean.Nat3"], seltrap[,"Mean.Ard1"], main="Nat3 vs Ard1", xlab="Nat3", ylab="Ard1", xlim=c(-4.5, 6.5), ylim=c(-4.5, 6.5), type="p", pch=16)
points(seltrap[ind,"Mean.Nat3"], seltrap[ind,"Mean.Ard1"], type="p", pch=16, col="red")
abline(h=0, v=0)
abline(h=0.8, v=0.8, lty=3)
ind = which(seltrap[,"Mean.Mak3"]>=0.8 | seltrap[,"Mean.Ard1"]>=0.8, arr.ind=T)
plot(seltrap[,"Mean.Mak3"], seltrap[,"Mean.Ard1"], main="Mak3 vs Ard1", xlab="Mak3", ylab="Ard1", xlim=c(-4.5, 6.5), ylim=c(-4.5, 6.5), type="p", pch=16)
points(seltrap[ind,"Mean.Mak3"], seltrap[ind,"Mean.Ard1"], type="p", pch=16, col="red")
abline(h=0, v=0)
abline(h=0.8, v=0.8, lty=3)
ind = which(seltrap[,"Mean.Mak3"]>=0.8 | seltrap[,"Mean.Nat3"]>=0.8, arr.ind=T)
plot(seltrap[,"Mean.Mak3"], seltrap[,"Mean.Nat3"], main="Mak3 vs Nat3", xlab="Mak3", ylab="Nat3", xlim=c(-4.5, 6.5), ylim=c(-4.5, 6.5), type="p", pch=16)
points(seltrap[ind,"Mean.Mak3"], seltrap[ind,"Mean.Nat3"], type="p", pch=16, col="red")
abline(h=0, v=0)
abline(h=0.8, v=0.8, lty=3)
dev.off()

# Levels of contaminations 
natAall = find_enrichedResidues_nter(seltrap, log2="Ard1", thresh=0.8, threshPval=0.001, limma=T, fileName="outputData/seltrap/NatA_recap")
natBall = find_enrichedResidues_nter(seltrap, log2="Nat3", thresh=0.8, threshPval=0.001, limma=T, fileName="outputData/seltrap/NatB_recap")
natCall = find_enrichedResidues_nter(seltrap, log2="Mak3", thresh=0.8, threshPval=0.001, limma=T, fileName="outputData/seltrap/NatC_recap")
map1all = find_enrichedResidues_nter(seltrap, log2="Map1", thresh=0.8, threshPval=0.001, limma=T, fileName="outputData/seltrap/Map1_recap")
map2all = find_enrichedResidues_nter(seltrap, log2="Map2", thresh=0.8, threshPval=0.001, limma=T, fileName="outputData/seltrap/Map2_recap")

# Study of the proportion of unexpected targets
thresh = c(0.8, seq(1, 3, by=0.5))
residues = list(Ard1=c("S","A","G","T","V"), Nat3=c("D","E","N","Q","H"), Mak3=c("F","L","I","Y","M","K"))
starts = sapply(residues, function(x)paste0("M", x))
enzymes = c("Ard1", "Nat3", "Mak3")
tabCount = c()
totalProteome = c()
for(i in enzymes){
  myCol = paste("Mean.", i, sep="")
  limma = paste(i, ".limma", sep="")
  tot = c()
  exp = c()
  hgtExp = c()
  notExp = c()
  alt = c()
  hgtAlt = c()
  # Total in proteome
  totProteome = length(unique(substr(seltrap[,"nter"], 1, 10)))
  expProteome = seltrap[,"nter"][substr(seltrap[,"nter"],1,2) %in% starts[[i]]]
  expProteome = length(unique(substr(expProteome, 1, 10)))
  notExpProteome = totProteome - expProteome
  # Total alt starts
  # withoutP2 = substr(seltrap[,"nter"], 3, nchar(seltrap[,"nter"]))
  # totAlt = unique(unlist(sapply(starts[[i]], function(x)grep(x, withoutP2, ignore.case=TRUE))))
  # altProteome = length(unique(substr(seltrap[totAlt, "nter"], 1, 10)))
  # Alt starts among not expected
  notExpProteome = seltrap[,"nter"][!substr(seltrap[,"nter"],1,2) %in% starts[[i]]]
  withoutP2 = substr(notExpProteome, 3, 50)
  totAlt = unique(unlist(sapply(starts[[i]], function(x)grep(x, withoutP2, ignore.case=TRUE))))
  altProteome = length(unique(substr(notExpProteome[totAlt], 1, 10)))
  notExpProteome = totProteome - expProteome
  inProteome = c(totProteome, expProteome, notExpProteome, "", altProteome, "")
  for(j in thresh){
    targets = seltrap[seltrap[,myCol]>=j & seltrap[,limma]=="yes","nter"]
    expected = targets[substr(targets,1,2) %in% starts[[i]]]
    notExpected = targets[!substr(targets,1,2) %in% starts[[i]]]
    withoutP2 = substr(notExpected, 3, nchar(notExpected))
    altStarts = unique(unlist(sapply(starts[[i]], function(x)grep(x, withoutP2, ignore.case=TRUE))))
    # Keep
    tot = c(tot, length(unique(substr(targets, 1, 10))))
    exp = c(exp, length(unique(substr(expected, 1, 10))))
    hgtExp = c(hgtExp, hgt(length(unique(substr(expected, 1, 10))), expProteome, length(unique(substr(targets, 1, 10))), totProteome))
    notExp = c(notExp, length(unique(substr(notExpected, 1, 10))))
    alt = c(alt, length(unique(substr(notExpected[altStarts], 1, 10))))
    hgtAlt = c(hgtAlt, hgt(length(unique(substr(notExpected[altStarts], 1, 10))), altProteome, length(unique(substr(notExpected, 1, 10))), notExpProteome))
  }
  myTab = cbind(rbind(tot, exp, notExp, hgtExp, alt, hgtAlt), inProteome)
  tabCount = rbind(tabCount, myTab)
}
colnames(tabCount) = c(thresh, "inProteome")
rownames(tabCount) = unlist(lapply(enzymes, function(x)paste0(x, c("_tot", "_exp", "_notExp", "_hgtExp", "_alt", "_hgtAlt"))))
# Find R and K at position 3 in proteome and in NatC targets
totR = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "R"]; totR = length(unique(substr(totR, 1, 10)))
totExp = seltrap[,"nter"][substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totExp = length(unique(substr(totExp, 1, 10)))
totNoExp = seltrap[,"nter"][!substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totNoExp = length(unique(substr(totNoExp, 1, 10)))
totRexp = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "R" & substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totRexp = length(unique(substr(totRexp, 1, 10)))
totRnotExp = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "R" & !substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totRnotExp = length(unique(substr(totRnotExp, 1, 10)))
totK = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "K"]; totK = length(unique(substr(totK, 1, 10)))
totKexp = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "K" & substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totKexp = length(unique(substr(totKexp, 1, 10)))
totKnotExp = seltrap[,"nter"][substr(seltrap[,"nter"], 3, 3) == "K" & !substr(seltrap[,"nter"], 1, 2) %in% starts[["Mak3"]]]; totKnotExp = length(unique(substr(totKnotExp, 1, 10)))
inProteome = c(totRexp, "", totRnotExp, "", totKexp, "", totKnotExp, "")
myCol = paste("Mean.", "Mak3", sep="")
limma = paste("Mak3", ".limma", sep="")
Rexpected = c()
hgtRexpected = c()
RnotExpected = c()
hgtRnotExpected = c()
Kexpected = c()
hgtKexpected = c()
KnotExpected = c()
hgtKnotExpected = c()
for(j in thresh){
  targets = seltrap[seltrap[,myCol]>=j & seltrap[,limma]=="yes","nter"]
  expected = targets[substr(targets,1,2) %in% starts[["Mak3"]]]
  Rexp = expected[substr(expected, 3, 3) == "R"]
  Kexp = expected[substr(expected, 3, 3) == "K"]
  notExpected = targets[!substr(targets,1,2) %in% starts[["Mak3"]]]
  RnotExp = notExpected[substr(notExpected, 3, 3) == "R"]
  KnotExp = notExpected[substr(notExpected, 3, 3) == "K"]
  # Keep
  Rexpected = c(Rexpected, length(unique(substr(Rexp, 1, 10))))
  hgtRexpected = c(hgtRexpected, hgt(length(unique(substr(Rexp, 1, 10))), totRexp, length(unique(substr(expected, 1, 10))), totExp))
  RnotExpected = c(RnotExpected, length(unique(substr(RnotExp, 1, 10))))
  hgtRnotExpected = c(hgtRnotExpected, hgt(length(unique(substr(RnotExp, 1, 10))), totRnotExp, length(unique(substr(notExpected, 1, 10))), totNoExp))
  Kexpected = c(Kexpected, length(unique(substr(Kexp, 1, 10))))
  hgtKexpected = c(hgtKexpected, hgt(length(unique(substr(Kexp, 1, 10))), totKexp, length(unique(substr(expected, 1, 10))), totExp))
  KnotExpected = c(KnotExpected, length(unique(substr(KnotExp, 1, 10))))
  hgtKnotExpected = c(hgtKnotExpected, hgt(length(unique(substr(KnotExp, 1, 10))), totKnotExp, length(unique(substr(notExpected, 1, 10))), totNoExp))
}
tabRK = rbind(Rexpected, hgtRexpected, RnotExpected, hgtRnotExpected, Kexpected, hgtKexpected, KnotExpected, hgtKnotExpected)
tabRK = cbind(tabRK, inProteome)
colnames(tabRK) = c(thresh, "inProteome")
tabAll = rbind(tabCount, tabRK)
write.table(tabAll, "outputData/seltrap/altStart_recap.txt", sep="\t", quote=F, row.names=T, col.names=NA)

# Mak3 logos
# Logos of best expected targets
expected = seltrap[which(seltrap[,"Mean.Mak3"]>=3 & seltrap[,"Mak3.limma"]=="yes" & seltrap[,"n2"] %in% c("F","L","I","Y","M","K")),"nter"]
seqs = AAStringSet(expected); names(seqs) = paste0("seq", 1:length(seqs))
create_seqLogo(AAStringSet(seqs), pos=1:3, perc=100, ignore.pos2=F, uniqueNter=T, lengthNter=10, fileName="outputData/seltrap/logo_exp.png")
# Logo of best not expected targets
notExpected = seltrap[which(seltrap[,"Mean.Mak3"]>=3 & seltrap[,"Mak3.limma"]=="yes" & !seltrap[,"n2"] %in% c("F","L","I","Y","M","K")),"nter"]
seqs = AAStringSet(notExpected); names(seqs) = paste0("seq", 1:length(seqs))
create_seqLogo(AAStringSet(seqs), pos=1:3, perc=100, ignore.pos2=F, uniqueNter=T, lengthNter=10, fileName="outputData/seltrap/logo_notExp.png")

## Comparison of sel-TRAP and COFRADIC targets

# Comparison considering all seltrap targets
sumNatA = length(unique(c(natAcof, natAst)))
sumNatB = length(unique(c(natBcof, natBst)))
sumNatC = length(unique(c(natCcof, natCst)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAst))/sumNatA*100, length(intersect(natAcof, natAst))/sumNatA*100, length(setdiff(natAst, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBst))/sumNatB*100, length(intersect(natBcof, natBst))/sumNatB*100, length(setdiff(natBst, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCst))/sumNatC*100, length(intersect(natCcof, natCst))/sumNatC*100, length(setdiff(natCst, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAst)), length(intersect(natAcof, natAst)), length(setdiff(natAst, natAcof))),
  natB = c(length(setdiff(natBcof, natBst)), length(intersect(natBcof, natBst)), length(setdiff(natBst, natBcof))),
  natC = c(length(setdiff(natCcof, natCst)), length(intersect(natCcof, natCst)), length(setdiff(natCst, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap_vs_cofradic/comparison_nb_targets.txt", sep="\t", quote=F, row.names=T, col.names=NA)

# Same but when considering only proteins with compliant N-termini in sel-trap data
sumNatA = length(unique(c(natAcof, natAstClean)))
sumNatB = length(unique(c(natBcof, natBstClean)))
sumNatC = length(unique(c(natCcof, natCstClean)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAstClean))/sumNatA*100, length(intersect(natAcof, natAstClean))/sumNatA*100, length(setdiff(natAstClean, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBstClean))/sumNatB*100, length(intersect(natBcof, natBstClean))/sumNatB*100, length(setdiff(natBstClean, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCstClean))/sumNatC*100, length(intersect(natCcof, natCstClean))/sumNatC*100, length(setdiff(natCstClean, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAstClean)), length(intersect(natAcof, natAstClean)), length(setdiff(natAstClean, natAcof))),
  natB = c(length(setdiff(natBcof, natBstClean)), length(intersect(natBcof, natBstClean)), length(setdiff(natBstClean, natBcof))),
  natC = c(length(setdiff(natCcof, natCstClean)), length(intersect(natCcof, natCstClean)), length(setdiff(natCstClean, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap_vs_cofradic/comparison_nb_targets_clean.txt", sep="\t", quote=F, row.names=T, col.names=NA)

# Comparison of overlap between alt starts in cofradic and seltrap
# For each NAT, get the name of proteins with a alt start
altStartsSeltrap = list()
thresh = c(0.8, 1, 1.5, 2, 2.5, 3, 3.5, 4)
residues = list(Ard1=c("S","A","G","T","V"), Nat3=c("D","E","N","Q","H"), Mak3=c("F","L","I","Y","M","K"))
starts = sapply(residues, function(x)paste0("M", x))
enzymes = c("Ard1", "Nat3", "Mak3")
tabCount = c()
for(i in enzymes){
  myCol = paste("Mean.", i, sep="")
  limma = paste(i, ".limma", sep="")
  targets = seltrap[seltrap[,myCol]>=0.8 & seltrap[,limma]=="yes","nter"]
  notExpected = targets[!substr(targets,1,2) %in% starts[[i]]]
  withoutP2 = substr(notExpected, 3, nchar(notExpected))
  altStarts = unique(unlist(sapply(starts[[i]], function(x)grep(x, withoutP2, ignore.case=TRUE))))
  myNter = notExpected[altStarts]
  altStartsSeltrap[[i]] = unique(seltrap[seltrap[,"nter"] %in% myNter, "uniprot"])
}
# In cofradic
natAcof = unique(altNatA[,"accession"]); natBcof = unique(altNatB[,"accession"]); natCcof = unique(altNatC[,"accession"])
# In seltrap
natAst = altStartsSeltrap[["Ard1"]]; natBst = altStartsSeltrap[["Nat3"]]; natCst = altStartsSeltrap[["Mak3"]]
# Comparison
sumNatA = length(unique(c(natAcof, natAst)))
sumNatB = length(unique(c(natBcof, natBst)))
sumNatC = length(unique(c(natCcof, natCst)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAst))/sumNatA*100, length(intersect(natAcof, natAst))/sumNatA*100, length(setdiff(natAst, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBst))/sumNatB*100, length(intersect(natBcof, natBst))/sumNatB*100, length(setdiff(natBst, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCst))/sumNatC*100, length(intersect(natCcof, natCst))/sumNatC*100, length(setdiff(natCst, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAst)), length(intersect(natAcof, natAst)), length(setdiff(natAst, natAcof))),
  natB = c(length(setdiff(natBcof, natBst)), length(intersect(natBcof, natBst)), length(setdiff(natBst, natBcof))),
  natC = c(length(setdiff(natCcof, natCst)), length(intersect(natCcof, natCst)), length(setdiff(natCst, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap_vs_cofradic/comparison_altStarts.txt", sep="\t", quote=F, row.names=T, col.names=NA)

## Tables of alt starts

## Yeast

# Find mitochondrial proteins in yeast according to uniprot annotations
data = treat_data("sac", loc="inputData")
mito = getGenesInGo("sac", data, "mitochondrion")
# Find cleavage site of mts
# First from uniprot
mts = seltrap[which(seltrap[,"mts"]=="yes"), "uniprot"]
tab = read.table("inputData/up000002311.tsv", sep="\t", header=T, fill=T, quote="", colClass="character")
cleavage = sapply(mts, function(x)unlist(strsplit(tab[which(tab[,"Entry"]==x),"Transit.peptide"], split="\\.."))[2])
cleavage = sapply(cleavage, function(x)unlist(strsplit(x, split=";"))[1])
cleavage = gsub("?", "", cleavage)
cleavage = suppressWarnings(as.numeric(cleavage))
names(cleavage) = mts
# Then add missing cleavage sites from targetP 2.0
missing = names(cleavage)[is.na(cleavage)]
targetp = read.table("inputData/Scerevisiae_targetP2.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
cleavageTargetP = sapply(missing, function(x)unlist(strsplit(targetp[which(targetp[,"ID"]==x), "CS.Position"], split=": "))[2])
cleavageTargetP = suppressWarnings(as.numeric(sapply(cleavageTargetP, function(x)unlist(strsplit(x, split="-"))[1])))
cleavage[missing] = cleavageTargetP
startMatureProtein = cleavage + 1

# Find altStarts in cofradic
nat = c(rep("NatA", times=nrow(altNatA)), rep("NatB", times=nrow(altNatB)), rep("NatC", times=nrow(altNatC)))
tabAlt = cbind(nat, rbind(altNatA, altNatB, altNatC))
add = t(sapply(tabAlt[,"accession"], function(x)seltrap[which(seltrap[,"uniprot"]==x), c("geneNames", "nter", "Mean.Ard1", "Mean.Nat3", "Mean.Mak3", "Ard1.limma", "Nat3.limma", "Mak3.limma", "Ard1.enriched", "Nat3.enriched", "Mak3.enriched", "mts", "inMitoGo")][1,]))
add = apply(add, c(1,2), unlist)
tabAlt = cbind(tabAlt, add)
tabAlt[tabAlt[,"nat"]=="NatA","start"] = as.numeric(tabAlt[tabAlt[,"nat"]=="NatA", "start"])-1
# Find altStarts in sel-TRAP
nat = c(rep("NatA", times=length(altStartsSeltrap[["Ard1"]])), rep("NatB", times=length(altStartsSeltrap[["Nat3"]])), rep("NatC", times=length(altStartsSeltrap[["Mak3"]])))
tabAltst = rbind(seltrap[which(seltrap[,"uniprot"] %in% altStartsSeltrap[["Ard1"]]),], seltrap[which(seltrap[,"uniprot"] %in% altStartsSeltrap[["Nat3"]]),], seltrap[which(seltrap[,"uniprot"] %in% altStartsSeltrap[["Mak3"]]),])
tabAltst = cbind(nat, tabAltst)
# Common
inter = intersect(tabAlt[,"accession"], tabAltst[,"uniprot"])
tabAltst = tabAltst[which(!tabAltst[,"uniprot"] %in% inter),]
start = sapply(1:nrow(tabAltst), function(x){
  if(tabAltst[x,"nat"] == "NatA") starts = c("MS", "MA", "MT", "MG", "MV") else if(tabAltst[x,"nat"] == "NatB") starts = c("MD", "ME", "MN", "MQ", "MH") else starts = c("ML", "MF", "MI", "MK", "MY", "MM")
  findPos = min(unlist(gregexpr(paste(starts, collapse = "|"), tabAltst[x, "nter"])))
  # if(tabAltst[x,"nat"] == "NatA") findPos = findPos + 1
  return(findPos)})
sequence = substr(tabAltst[,"nter"], start, nchar(tabAltst[,"nter"]))
tabst = cbind(nat=tabAltst[,"nat"], accession=tabAltst[,"uniprot"], start, P1=substr(sequence, 1, 1), P2=substr(sequence, 2, 2), sequence, acwt=rep("", times=nrow(tabAltst)), tabAltst[,c("geneNames", "nter", "Mean.Ard1", "Mean.Nat3", "Mean.Mak3", "Ard1.limma", "Nat3.limma", "Mak3.limma", "Ard1.enriched", "Nat3.enriched", "Mak3.enriched", "mts", "inMitoGo")])
tabAll = rbind(tabAlt, tabst)
colnames(tabAll)[colnames(tabAll)=="P1"] = "P1'"; colnames(tabAll)[colnames(tabAll)=="P2"] = "P2'"; colnames(tabAll)[colnames(tabAll)=="nat"] = "nat'"
P2 = substr(tabAll[,"nter"], 2, 2)
nat = sapply(P2, function(x){if(x %in% c("S", "T", "A", "G", "V")) return("NatA") else if(x %in% c("D", "E", "N", "Q")) return("NatB") else if(x == "H") return("NatB/NatC") else if (x %in% c("F", "L", "I", "M", "K", "Y", "W")) return("NatC") else return("")})
tabAll = cbind(tabAll, P2, nat)
# Add column of position of the mature protein in alt start table
cleavage = as.numeric(cleavage)
startMatureProtein = sapply(tabAll[,"accession"], function(x){if(x %in% mts) return(cleavage[x]+1) else return("")})
tabAll = cbind(tabAll, startMatureProtein)

# Compare number of mts (uniprot annotation) in cofradic and sel-TRAP
# In cofradic
natAcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 1) %in% c("S", "A", "T", "G", "V") & completeTaby[,"acwt"]>=10 & completeTaby[,"accession"] %in% mts), "accession"])
natBcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ", "MH") & completeTaby[,"acwt"]>=10 & completeTaby[,"start"]==1 & completeTaby[,"accession"] %in% mts), "accession"])
natCcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MF", "ML", "MI", "MY", "MK", "MM", "MS", "MV") & completeTaby[,"acwt"]>=10 & completeTaby[,"accession"] %in% mts), "accession"])
# In seltrap
natAst = seltrap[which(seltrap[,"Mean.Ard1"]>=0.8 & seltrap[,"Ard1.limma"]=="yes" & seltrap[,"n2"] %in% c("S","T","A","G","V") & seltrap[,"uniprot"] %in% mts),"uniprot"]
natBst = seltrap[which(seltrap[,"Mean.Nat3"]>=0.8 & seltrap[,"Nat3.limma"]=="yes" & seltrap[,"n2"] %in% c("D","E","N","Q","H") & seltrap[,"uniprot"] %in% mts),"uniprot"]
natCst = seltrap[which(seltrap[,"Mean.Mak3"]>=0.8 & seltrap[,"Mak3.limma"]=="yes" & seltrap[,"n2"] %in% c("F","L","I","Y","K","M","Q","W","H") & seltrap[,"uniprot"] %in% mts),"uniprot"]
# Comparison
sumNatA = length(unique(c(natAcof, natAst)))
sumNatB = length(unique(c(natBcof, natBst)))
sumNatC = length(unique(c(natCcof, natCst)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAst))/sumNatA*100, length(intersect(natAcof, natAst))/sumNatA*100, length(setdiff(natAst, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBst))/sumNatB*100, length(intersect(natBcof, natBst))/sumNatB*100, length(setdiff(natBst, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCst))/sumNatC*100, length(intersect(natCcof, natCst))/sumNatC*100, length(setdiff(natCst, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAst)), length(intersect(natAcof, natAst)), length(setdiff(natAst, natAcof))),
  natB = c(length(setdiff(natBcof, natBst)), length(intersect(natBcof, natBst)), length(setdiff(natBst, natBcof))),
  natC = c(length(setdiff(natCcof, natCst)), length(intersect(natCcof, natCst)), length(setdiff(natCst, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap/Comparison_mts.txt", sep="\t", quote=F, row.names=T, col.names=NA)

# for alt starts, Compare number of mts (uniprot annotation) in cofradic and sel-TRAP: only among alt starts
# In cofradic
natAcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatA" & tabAlt[,"mts"]=="yes"), "accession"])
natBcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatB" & tabAlt[,"mts"]=="yes"), "accession"])
natCcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatC" & tabAlt[,"mts"]=="yes"), "accession"])
# In seltrap
natAst = intersect(altStartsSeltrap[["Ard1"]], mts) 
natBst = intersect(altStartsSeltrap[["Nat3"]], mts)
natCst = intersect(altStartsSeltrap[["Mak3"]], mts)
# Comparison
sumNatA = length(unique(c(natAcof, natAst)))
sumNatB = length(unique(c(natBcof, natBst)))
sumNatC = length(unique(c(natCcof, natCst)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAst))/sumNatA*100, length(intersect(natAcof, natAst))/sumNatA*100, length(setdiff(natAst, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBst))/sumNatB*100, length(intersect(natBcof, natBst))/sumNatB*100, length(setdiff(natBst, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCst))/sumNatC*100, length(intersect(natCcof, natCst))/sumNatC*100, length(setdiff(natCst, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAst)), length(intersect(natAcof, natAst)), length(setdiff(natAst, natAcof))),
  natB = c(length(setdiff(natBcof, natBst)), length(intersect(natBcof, natBst)), length(setdiff(natBst, natBcof))),
  natC = c(length(setdiff(natCcof, natCst)), length(intersect(natCcof, natCst)), length(setdiff(natCst, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap_vs_cofradic/comparison_mts_altStarts.txt", sep="\t", quote=F, row.names=T, col.names=NA)

# For alt starts, compare number of mitochondrial proteins
# In cofradic
natAcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatA"), "accession"]); natAcof = natAcof[natAcof %in% mito]
natBcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatB"), "accession"]); natBcof = natBcof[natBcof %in% mito]
natCcof = unique(tabAlt[which(tabAlt[,"nat"]=="NatC"), "accession"]); natCcof = natCcof[natCcof %in% mito]
# In seltrap
natAst = intersect(altStartsSeltrap[["Ard1"]], mito) 
natBst = intersect(altStartsSeltrap[["Nat3"]], mito)
natCst = intersect(altStartsSeltrap[["Mak3"]], mito)
# Comparison
sumNatA = length(unique(c(natAcof, natAst)))
sumNatB = length(unique(c(natBcof, natBst)))
sumNatC = length(unique(c(natCcof, natCst)))
myTab = cbind(
  natA = c(length(setdiff(natAcof, natAst))/sumNatA*100, length(intersect(natAcof, natAst))/sumNatA*100, length(setdiff(natAst, natAcof))/sumNatA*100),
  natB = c(length(setdiff(natBcof, natBst))/sumNatB*100, length(intersect(natBcof, natBst))/sumNatB*100, length(setdiff(natBst, natBcof))/sumNatB*100),
  natC = c(length(setdiff(natCcof, natCst))/sumNatC*100, length(intersect(natCcof, natCst))/sumNatC*100, length(setdiff(natCst, natCcof))/sumNatC*100))
rownames(myTab) = c("cofradic", "common", "seltrap")
myTab2 = cbind(
  natA = c(length(setdiff(natAcof, natAst)), length(intersect(natAcof, natAst)), length(setdiff(natAst, natAcof))),
  natB = c(length(setdiff(natBcof, natBst)), length(intersect(natBcof, natBst)), length(setdiff(natBst, natBcof))),
  natC = c(length(setdiff(natCcof, natCst)), length(intersect(natCcof, natCst)), length(setdiff(natCst, natCcof))))
rownames(myTab2) = c("cofradic", "common", "seltrap")
keep = cbind(myTab2, myTab)
colnames(keep) = c("nbNatA", "nbNatB", "nbNatC", "percNatA", "percNatB", "percNatC")
write.table(keep, "outputData/seltrap_vs_cofradic/comparison_mitoGo_altStarts.txt", sep="\t", quote=F, row.names=T, col.names=NA)

## Human

# Get mitochondrial proteins according to uniprot annotation and add cleavage site
# Mito
hdata = treat_data("hom", loc="inputData", filterTr=F)
hmito = getGenesInGo("hom", hdata, "mitochondrion")
# mts
tab = read.table("inputData/up000005640.tsv", sep="\t", header=T, fill=T, quote="", colClass="character")
hmts = get_mtsProteins("up000005640", loc="inputData")
cleavage = sapply(hmts, function(x)unlist(strsplit(tab[which(tab[,"Entry"]==x),"Transit.peptide"], split="\\.."))[2])
cleavage = sapply(cleavage, function(x)unlist(strsplit(x, split=";"))[1])
cleavage = gsub("?", "", cleavage)
cleavage = suppressWarnings(as.numeric(cleavage))
names(cleavage) = hmts
# Then add missing cleavage sites from targetP 2.0
missing = names(cleavage)[is.na(cleavage)]
targetp = read.table("inputData/Hsapiens_targetP2.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
cleavageTargetP = sapply(missing, function(x)unlist(strsplit(targetp[which(targetp[,"ID"]==x), "CS.Position"], split=": "))[2])
cleavageTargetP = unlist(sapply(cleavageTargetP, function(x)ifelse(!is.na(x), unlist(strsplit(x, split="-"))[1], NA)))
cleavage[names(cleavageTargetP)] = cleavageTargetP
# Sequences
seqs = readAAStringSet("inputData/up000005640.fasta")
uniprot_id = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])

# Create table of alt starts 
nat = c(rep("NatA", times=nrow(haltNatA)), rep("NatB", times=nrow(haltNatB)), rep("NatC", times=nrow(haltNatC)), rep("NatC / NatE / NatF", times=nrow(haltNatCEF)))
htabAlt = cbind(nat, rbind(haltNatA, haltNatB, haltNatC, haltNatCEF))
inMito = ifelse(htabAlt[,"accession"] %in% hmito, "yes", "no")
hasMts = ifelse(htabAlt[,"accession"] %in% hmts, "yes", "no")
startMatureProtein = sapply(htabAlt[,"accession"], function(x){if(x %in% hmts) return(as.numeric(cleavage[x])+1) else return("")})
nter = sapply(htabAlt[,"accession"], function(x)ifelse(x %in% names(seqs), substr(as.character(seqs[x]), 1, 50), ""))
htabAlt = cbind(htabAlt, nter, inMito, hasMts, startMatureProtein)

## Add information from Pines' and brar's article

# Read and combine tables from Pines and Brar
# Yeast genes
yeast = read.table("inputData/yeast.txt", sep="\t", header=T, colClass="character")
# Pines (add uniprot names)
pines = read.table("inputData/Pines_TableS8_nofilter_nohead.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
uniprot = sapply(pines[,"ORF"], function(x)yeast[yeast[,2]==x, 1][1])
pines = cbind(pines, uniprot)
# Brar
brar = read.table("inputData/Brar_Table_modified_reduced.txt", sep="\t", header=T, colClass="character", quote="", fill=T)
uniprot = sapply(brar[,"orfname"], function(x)yeast[yeast[,2]==x, 1][1])
brar = cbind(brar, uniprot)
# Combined
newTab = c()
for(i in unique(pines[,"uniprot"])){
  if(i %in% brar[,"uniprot"]) keep = c(unlist(pines[which(pines[,"uniprot"]==i),][1,]), unlist(brar[which(brar[,"uniprot"]==i),][1,]))
  else keep = c(unlist(pines[which(pines[,"uniprot"]==i),][1,]), rep("", times=ncol(brar)))
  newTab = rbind(newTab, keep)
}
colnames(newTab) = c(colnames(pines), colnames(brar))
pinesBrar = newTab[,c(2, 3:28, 29:40)]

# Add to yeast altStart table
tabAllPinesBrar = c()
for(i in 1:nrow(tabAll)){
  if(tabAll[i, "accession"] %in% pinesBrar[,"uniprot"]) keep = c(tabAll[i,], pinesBrar[which(pinesBrar[,"uniprot"]==tabAll[i,"accession"]),])
  else keep = c(tabAll[i,], rep("", times=ncol(pinesBrar)))
  tabAllPinesBrar = rbind(tabAllPinesBrar, keep)
}
tabAllPinesBrar = tabAllPinesBrar[,setdiff(colnames(tabAllPinesBrar), "uniprot")]
write.table(tabAllPinesBrar, "outputData/seltrap_vs_cofradic/tabAlt_all_PinesBrar.txt", sep="\t", row.names=F, col.names=T, quote=F)

## Create table with nat targets


## In yeast

# Targets cofradic
natAcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 1) %in% c("S", "A", "T", "G", "V") & completeTaby[,"acwt"]>=10), "accession"])
natBcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ", "MH") & completeTaby[,"acwt"]>=10 & completeTaby[,"start"]==1), "accession"])
natCcof = unique(completeTaby[which(substr(completeTaby[,"sequence"], 1, 2) %in% c("MF", "ML", "MI", "MY", "MK", "MM", "MS", "MV") & completeTaby[,"acwt"]>=10), "accession"])
# Targets seltrap
natAstClean = seltrap[which(seltrap[,"Mean.Ard1"]>=0.8 & seltrap[,"Ard1.limma"]=="yes" & seltrap[,"n2"] %in% c("S","T","A","G","V")),"uniprot"]
natBstClean = seltrap[which(seltrap[,"Mean.Nat3"]>=0.8 & seltrap[,"Nat3.limma"]=="yes" & seltrap[,"n2"] %in% c("D","E","N","Q","H")),"uniprot"]
natCstClean = seltrap[which(seltrap[,"Mean.Mak3"]>=0.8 & seltrap[,"Mak3.limma"]=="yes" & seltrap[,"n2"] %in% c("F","L","I","Y","K","M","Q","W","H")),"uniprot"]

# NatA
cof = natAcof
st = natAstClean
myStart = "2"
tab = c()
for(i in unique(c(cof, st))){
  if(i %in% completeTaby[,"accession"] & !i %in% seltrap[,"uniprot"]) keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & completeTaby[,"start"]==myStart),]), rep("", times=ncol(seltrap)))
  else if(i %in% seltrap[,"uniprot"] & !i %in% completeTaby[,"accession"]) keep = c(rep("", times=ncol(completeTaby)), unlist(seltrap[which(seltrap[,"uniprot"]==i),]))
  else keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & completeTaby[,"start"]==myStart),]), unlist(seltrap[which(seltrap[,"uniprot"]==i),][1,]))
  tab = rbind(tab, keep)
}
colnames(tab) = c(colnames(completeTaby), colnames(seltrap))
uniprot = sapply(1:nrow(tab), function(x)ifelse(tab[x, "uniprot"]!="", tab[x,"uniprot"], tab[x,"accession"]))
exp = sapply(uniprot, function(x)if(x %in% cof & !x %in% st) "cofradic" else if(x %in% st & !x %in% cof) "seltrap" else "both")
tabA = cbind(uniprot, tab[,setdiff(colnames(tab), c("accession", "uniprot"))], exp)
write.table(tabA, "outputData/seltrap_vs_cofradic/NatA_targets.txt", sep="\t", quote=F, col.names=T, row.names=F)

# NatB
cof = natBcof
st = natBstClean
tab = c()
for(i in unique(c(cof, st))){
  if(i %in% completeTaby[,"accession"] & !i %in% seltrap[,"uniprot"]) keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & startsWith(completeTaby[,"sequence"], "M") & substr(completeTaby[,"sequence"], 1, 2) != "MM"),]), rep("", times=ncol(seltrap)))
  else if(i %in% seltrap[,"uniprot"] & !i %in% completeTaby[,"accession"]) keep = c(rep("", times=ncol(completeTaby)), unlist(seltrap[which(seltrap[,"uniprot"]==i),]))
  else keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & startsWith(completeTaby[,"sequence"], "M") & substr(completeTaby[,"sequence"], 1, 2) != "MM"),]), unlist(seltrap[which(seltrap[,"uniprot"]==i),]))
  tab = rbind(tab, keep)
}
colnames(tab) = c(colnames(completeTaby), colnames(seltrap))
uniprot = sapply(1:nrow(tab), function(x)ifelse(tab[x, "uniprot"]!="", tab[x,"uniprot"], tab[x,"accession"]))
exp = sapply(uniprot, function(x)if(x %in% cof & !x %in% st) "cofradic" else if(x %in% st & !x %in% cof) "seltrap" else "both")
tabB = cbind(uniprot, tab[,setdiff(colnames(tab), c("accession", "uniprot"))], exp)
write.table(tabB, "outputData/seltrap_vs_cofradic/NatB_targets.txt", sep="\t", quote=F, col.names=T, row.names=F)

# NatC
cof = natCcof
st = natCstClean
tab = c()
for(i in unique(c(cof, st))){
  if(i %in% c("P34234", "P32324")) keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & startsWith(completeTaby[,"sequence"], "M") & substr(completeTaby[,"sequence"], 2, 2)!="N" & completeTaby[,"acwt"]>=10),]), unlist(seltrap[which(seltrap[,"uniprot"]==i),][1,])) # Peptides with two versions
  else if(i %in% completeTaby[,"accession"] & !i %in% seltrap[,"uniprot"]) keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & startsWith(completeTaby[,"sequence"], "M") & substr(completeTaby[,"sequence"], 2, 2)!="N"),]), rep("", times=ncol(seltrap)))
  else if(i %in% seltrap[,"uniprot"] & !i %in% completeTaby[,"accession"]) keep = c(rep("", times=ncol(completeTaby)), unlist(seltrap[which(seltrap[,"uniprot"]==i),]))
  else keep = c(unlist(completeTaby[which(completeTaby[,"accession"]==i & startsWith(completeTaby[,"sequence"], "M") & substr(completeTaby[,"sequence"], 2, 2)!="N"),]), unlist(seltrap[which(seltrap[,"uniprot"]==i),]))
  tab = rbind(tab, keep)
}
colnames(tab) = c(colnames(completeTaby), colnames(seltrap))
uniprot = sapply(1:nrow(tab), function(x)ifelse(tab[x, "uniprot"]!="", tab[x,"uniprot"], tab[x,"accession"]))
exp = sapply(uniprot, function(x)if(x %in% cof & !x %in% st) "cofradic" else if(x %in% st & !x %in% cof) "seltrap" else "both")
tabC = cbind(uniprot, tab[,setdiff(colnames(tab), c("accession", "uniprot"))], exp)
write.table(tabC, "outputData/seltrap_vs_cofradic/NatC_targets.txt", sep="\t", quote=F, col.names=T, row.names=F)

# NatA vs natC
keep = tabA[,"uniprot"][tabA[,"uniprot"] %in% tabC[,"uniprot"]]
tabAC = rbind(tabA[which(tabA[,"uniprot"] %in% keep),], tabC[which(tabC[,"uniprot"] %in% keep),])
nat = rep(c("NatA", "NatC"), each=length(keep))
tabAC = cbind(tabAC, nat)
tabAC = tabAC[order(tabAC[,"uniprot"]),]
write.table(tabAC, "outputData/seltrap_vs_cofradic/NatA-natC_common.txt", sep="\t", quote=F, row.names=F, col.names=T)

# NatB vs natC
keep = tabB[,"uniprot"][tabB[,"uniprot"] %in% tabC[,"uniprot"]]
tabBC = rbind(tabB[which(tabB[,"uniprot"] %in% keep),], tabC[which(tabC[,"uniprot"] %in% keep),])
nat = rep(c("NatB", "NatC"), each=length(keep))
tabBC = cbind(tabBC, nat)
tabBC = tabBC[order(tabBC[,"uniprot"]),]
write.table(tabBC, "outputData/seltrap_vs_cofradic/NatB-natC_common.txt", sep="\t", quote=F, row.names=F, col.names=T)

# Create a table combining all others
seqs = readAAStringSet("inputData/up000002311.fasta")
geneName = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split="GN="))[2]
  y = unlist(strsplit(y, split=" "))[1]
  return(y)})
description = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split=" "))
  y = paste(y[2:length(y)], collapse=" ")
  y = unlist(strsplit(y, split=" OS="))[1]
  return(y)})
uniprot = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
names(geneName) = uniprot; names(description) = uniprot
nat = c(rep("NatA", times=nrow(tabA)), rep("NatB", times=nrow(tabB)), rep("NatC", times=nrow(tabC)))
yeastTargets = cbind(rbind(tabA, tabB, tabC), nat)
yeastTargets = yeastTargets[!yeastTargets[,"uniprot"] %in% c(tabBC[,"uniprot"], tabAC[,"uniprot"]),]
yeastTargets = rbind(yeastTargets, c(tabBC[1, 1:54], "NatB_in_cofradic NatC_in_seltrap", "NatB / NatC"), tabAC)
nter_type = ifelse(substr(yeastTargets[,"sequence"],1,2) %in% c("MS", "MG", "MA", "MT", "MV", "MP", "MC"), "canonical_Imet_retention", "canonical_Imet_conventional")
yeastTargets = cbind(yeastTargets, nter_type)
yeastTargets[yeastTargets[,"geneNames"]=="", "geneNames"] = geneName[yeastTargets[yeastTargets[,"geneNames"]=="", "uniprot"]]
yeastTargets[yeastTargets[,"Description"]=="", "Description"] = description[yeastTargets[yeastTargets[,"Description"]=="", "uniprot"]]
yeastTargetsDef = cbind(accession=yeastTargets[,"uniprot"], geneName=yeastTargets[,"geneNames"], description=yeastTargets[,"Description"], yeastTargets[,c("sequence", "start", "P1", "P2", "acwt", "nter", "Mean.Ard1", "Mean.Nat3", "Mean.Mak3", "Ard1.limma", "Nat3.limma", "Mak3.limma", "Ard1.enriched", "Nat3.enriched", "Mak3.enriched", "inMitoGo")], hasMts=yeastTargets[,"mts"], exp=yeastTargets[,"exp"], NAT=yeastTargets[,"nat"], nter_type=yeastTargets[,"nter_type"])
mySeqs = sapply(yeastTargetsDef[,"accession"], function(x)as.character(seqs[uniprot==x]))
P2_canonical = as.character(substr(mySeqs, 2, 2))
yeastTargetsDef = cbind(yeastTargetsDef, P2_canonical=P2_canonical)

# Homogeneize tab with altStarts
nter_type = rep("altStart", times=nrow(tabAll))
exp = c(rep("cofradic", times=nrow(tabAlt)), rep("seltrap", times=nrow(tabAltst)))
bothExp = c(intersect(unique(altNatA[,"accession"]), altStartsSeltrap[["Ard1"]]), intersect(unique(altNatB[,"accession"]), altStartsSeltrap[["Nat3"]]), intersect(unique(altNatC[,"accession"]), altStartsSeltrap[["Mak3"]]))
colnames(tabAll)[c(1, 4, 5, 8, 19, 21, 22)] = c("NAT", "P1", "P2", "geneName", "hasMts", "P2_canonical", "NAT_canonical")
tabAllDef = cbind(tabAll, nter_type, exp, description=as.character(description[tabAll[,"accession"]]))
tabAllDef = cbind(tabAllDef[,colnames(yeastTargetsDef)], tabAllDef[,setdiff(colnames(tabAllDef), colnames(yeastTargetsDef))])
tabAllDef[tabAllDef[,"accession"] %in% bothExp, "exp"] = "both"

## In human

# Add column with NAT target
NAT = c()
for(i in 1:nrow(completeTabh)){
  if(completeTabh[i, "acwt"]>=10){
    if(substr(completeTabh[i, "sequence"], 1, 1) %in% c("S", "T", "A", "G", "V")) NAT = c(NAT, "NatA")
    else if(substr(completeTabh[i, "sequence"], 1, 2) %in% c("MD", "ME", "MN", "MQ") & completeTabh[i, "start"]==1) NAT = c(NAT, "NatB")
    else if(substr(completeTabh[i, "sequence"], 1, 2) %in% c("ML", "MF", "MY", "MI", "MM", "MK") & completeTabh[i,"start"]==1) NAT = c(NAT, "NatC")
    else if(substr(completeTabh[i, "sequence"], 1, 2) == "MH" & completeTabh[i, "start"]==1) NAT = c(NAT, "NatB / NatC")
    else if(substr(completeTabh[i, "sequence"], 1, 2) %in% c("MS", "MT", "MV", "MA", "MG", "MC") & completeTabh[i,"start"]==1) NAT = c(NAT, "NatC / NatE / NatF")
    else NAT = c(NAT, "")
  }
  else NAT = c(NAT, "")
}
canonical = table(NAT)[c("NatA", "NatB", "NatC")]
altStart = c(nrow(haltNatA), nrow(haltNatB), nrow(haltNatC))
tabCount = rbind(canonical, altStart)

# Add info
humanTargets = cbind(completeTabh, NAT=NAT)
humanTargets = humanTargets[humanTargets[,"NAT"]!="",]
# N-ter type
nter_type = ifelse(substr(humanTargets[,"sequence"], 1, 2) %in% c("MS", "MT", "MA", "MG", "MV", "MC", "MP") & humanTargets[,"start"] == 1, "canonical_Imet_retention", "canonical_Imet_conventional")
# Gene name and description
seqs = readAAStringSet("inputData/up000005640.fasta")
geneName = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split="GN="))[2]
  y = unlist(strsplit(y, split=" "))[1]
  return(y)})
description = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split=" "))
  y = paste(y[2:length(y)], collapse=" ")
  y = unlist(strsplit(y, split=" OS="))[1]
  return(y)})
uniprot = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
names(geneName) = uniprot
names(description) = uniprot
names(seqs) = uniprot
humanTargets = cbind(accession=humanTargets[,1], geneName=as.character(geneName[humanTargets[,"accession"]]), description=as.character(description[humanTargets[,"accession"]]), humanTargets[,2:6], nter=substr(as.character(seqs[humanTargets[,"accession"]]), 1, 50), inMitoGo=ifelse(humanTargets[,"accession"] %in% hmito, "yes", "no"), hasMts=ifelse(humanTargets[,"accession"] %in% hmts, "yes", "no"), NAT=humanTargets[,7], nter_type, P2_canonical=substr(as.character(seqs[humanTargets[,"accession"]]), 2, 2))
# Remove alt starts that were misannotated
seqs = readAAStringSet("inputData/up000005640.fasta")
names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
p2InTab = sapply(1:nrow(humanTargets), function(x)ifelse(humanTargets[x,"start"]=="1", humanTargets[x,"P2"], humanTargets[x,"P1"]))
p2InProt = as.character(substr(as.character(seqs[humanTargets[,"accession"]]), 2, 2))
hnewAlt = humanTargets[p2InTab != p2InProt, ]
humanTargets = humanTargets[p2InTab == p2InProt, ]

# Homogenize table with alt starts
htabAltDef = cbind(accession=htabAlt[,"accession"], geneName=as.character(geneName[htabAlt[,"accession"]]), description=as.character(description[htabAlt[,"accession"]]), htabAlt[,c(3:7, 9)], NAT=htabAlt[,"nat"], nter_type=rep("alt_start", times=nrow(htabAlt)), htabAlt[,10:11], nter=substr(as.character(seqs[htabAlt[,"accession"]]), 1, 50), P2_canonical=substr(as.character(seqs[htabAlt[,"accession"]]), 2, 2))
add = cbind(hnewAlt[, c("accession", "geneName", "description", "sequence", "start", "P1", "P2", "acwt")], inMito=hnewAlt[,"inMitoGo"], hnewAlt[, c("NAT", "nter_type", "hasMts")], startMatureProtein=rep("", times=nrow(hnewAlt)), hnewAlt[,c("nter", "P2_canonical")])
startPos = sapply(1:nrow(add), function(x)regexpr(add[x,"sequence"], add[x,"nter"]))
startPos[c(9,12)] = c(42, 50)
add = add[startPos != -1, ]
startPos = startPos[startPos != -1]
add[,"start"] = startPos
htabAltDef = rbind(htabAltDef, add)
NAT_canonical = sapply(htabAltDef[,"P2_canonical"], function(x){if(x %in% c("S", "T", "A", "G", "V")) return("NatA") else if(x %in% c("D", "E", "N", "Q")) return("NatB") else if(x == "H") return("NatB/NatC") else if (x %in% c("F", "L", "I", "M", "K", "Y", "W")) return("NatC") else return("")})
htabAltDef = cbind(htabAltDef, NAT_canonical)

### Supplementary tables

# S1: List of detected N-ter peptides in combined cofradic data
write.table(completeTaby, "outputData/sup_data/S1_cofradic_combined_data_yeast.txt", sep="\t", quote=F, row.names=F, col.names=T)
write.table(completeTabh, "outputData/sup_data/S1_cofradic_combined_data_human.txt", sep="\t", quote=F, row.names=F, col.names=T)

# S2: Table sel-TRAP
seqs = readAAStringSet("inputData/up000002311.fasta")
geneName = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split="GN="))[2]
  y = unlist(strsplit(y, split=" "))[1]
  return(y)})
description = sapply(names(seqs), function(x){
  y = unlist(strsplit(x, split=" "))
  y = paste(y[2:length(y)], collapse=" ")
  y = unlist(strsplit(y, split=" OS="))[1]
  return(y)})
uniprot = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
names(geneName) = uniprot; names(description) = uniprot
seltrap_def = cbind(accession=seltrap[,1], geneName=as.character(geneName[seltrap[,"uniprot"]]), description=as.character(description[seltrap[,"uniprot"]]), seltrap[,c(24:36, 39:49, 38)])
write.table(seltrap_def, "outputData/sup_data/S2_seltrap_all.txt", sep="\t", quote=F, row.names=F, col.names=T)

# S3: Best NatC targets
best = seltrap_def[seltrap_def[,"Mean.Mak3"]>=3 & seltrap_def[,"Mak3.limma"]=="yes",]
best = best[order(best[,"Mean.Mak3",], decreasing=T),]
write.table(best, "outputData/sup_data/S3_best_NatC_targets", sep="\t", quote=F, row.names=F, col.names=T)

# S4: All yeast targets
write.table(tabAllDef, "outputData/sup_data/S4_altStarts_yeast.txt", sep="\t", quote=F, row.names=F, col.names=T)
write.table(yeastTargetsDef, "outputData/sup_data/S4_allTargets_yeast.txt", sep="\t", quote=F, row.names=F, col.names=T)

# S6: All canonical targets
write.table(htabAltDef, "outputData/sup_data/S6_altStarts_human.txt", sep="\t", quote=F, row.names=F, col.names=T)
write.table(humanTargets, "outputData/sup_data/S6_allTargets_human.txt", sep="\t", quote=F, row.names=F, col.names=T)

