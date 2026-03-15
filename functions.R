## Functions


## Treat proteome and GO data

# Load necessary packages
init <- function(){
  library("ggplot2")
  library("viridis")
  library("curl")
  library("RSQLite")
  library("DBI")
  library("gplots")
  library("Biostrings")
  library("GO.db")
  library("mgsa")
  library("reshape2")
  library(ggpubr)
  library("ggseqlogo")
}

# Test whether data are available for this species
# Parameters: species = scientific name of the species of interest. The three first letters, in upper or lower case, are sufficient.
# Output: Index of the input species in the species_map table (empty integer if the species is not found).
is_species_available <- function(species){
  n = nchar(species)
  if(n<3){
    print("Error: the species name provided is too small.")
  }
  else{
    namu = tolower(species)
    namt = tolower(tapply(species_map[,"sname"],1:nrow(species_map),f<-function(x){return(substr(x,1,n))}))
    return(which(namt==namu))
  }
}

# Get UNIPROT proteome identifier
# Parameters: species = scientific name of the species of interest. The three first letters, in upper or lower case, are sufficient.
# Output: UNIPROT proteome identifier (UPID) of a given species
get_pId <- function(species){
  i = is_species_available(species)
  if(length(i)>0){return(tolower(species_map[i,"pId"]))}
  else{print("Error: UPID is not available for this species.")}
}

# Get species-specific mapping code
# Parameters: species = scientific name of the species of interest. The three first letters, in upper or lower case, are sufficient.
# Output: Species-specific mapping code of a given species
get_dbFile <- function(species){
  i = is_species_available(species)
  if(length(i)>0){return(species_map[i,"dbfile"])}
  else{print("Error: dbFILE is not available for this species.")}
}

# Get reference Database name
# Parameters: species = scientific name of the species of interest. The three first letters, in upper or lower case, are sufficient.
# Output: name of the reference DB for a given species
get_db <- function(species){
  i = is_species_available(species)
  if(length(i)>0){return(species_map[i,"db"])}
  else{print("Error: db is not available for this species.")}
}

# Get GO Consortium code
# Parameters: species = scientific name of the species of interest. The three first letters, in upper or lower case, are sufficient.
# Output: GO Consortium code of a given species
get_gocode <- function(species){
  i = is_species_available(species)
  if(length(i)>0){return(species_map[i,"scode"])}
  else{print("Error: GO annotations are not available for this species.")}
}

# Download Proteome: retrieves a proteome referenced in UNIPROT and stores it as a multi-fasta file
# Parameters: pId = proteome identifier (UPID); loc = location of the stored annotation file. Default to the current directory.
# Output: fasta file 
download_proteome <- function(pId, loc="."){
  require("curl")
  namIN = paste0("https://rest.uniprot.org/uniprotkb/stream?query=proteome:",pId,"&format=fasta")
  namOUT = paste0(loc,"/",tolower(pId),".fasta")
  curl_download(namIN,namOUT)
}

# Download GO Annotations: Retrieves GO annotations for a given species
# Parameters:  scode = species code as defined in the Gene Ontology Consortium resource (http://current.geneontology.org/products/pages/downloads.html); pId = proteome identifier (UPID); loc = location of the stored annotation file. Default to the current directory.
# GAF file
download_go_annotations <- function(scode, pId, loc="."){
  require("curl")
  namIN = paste0("http://current.geneontology.org/annotations/",scode,".gaf.gz")
  namOUT = paste0(loc,"/",tolower(pId),".gaf.gz")
  curl_download(namIN,namOUT)
}

# Download Uniprot <-> Reference DB mapping file from Uniprot: Retrieves the correspondence between Uniprot Ids and DB ids for a given species
# Parameters: dbfile = species-specific mapping code as defined in the species_map table; pId = proteome identifier (UPID); loc = location of the stored mapping file. Default to the current directory.
# Output: Mapping file
download_mapping <- function(dbfile, pId, loc="."){
  require("curl")
  if(!is.na(dbfile)){
    namIN = paste0("ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/",dbfile,"_idmapping.dat.gz")
    namOUT = paste0(loc,"/",tolower(pId),".idmapping.dat.gz")
    curl_download(namIN,namOUT)}
}

# Download sequence information: retrieves sequence information referenced in UNIPROT and stores it as a tsv file
# Parameters: pId = proteome identifier (UPID); loc = location of the stored annotation file. Default to the current directory.
# Output: tsv file 
download_seqInformation <- function(pId, loc="."){
  require("curl")
  namIN = paste0("https://rest.uniprot.org/uniprotkb/stream?query=",pId,"&fields=accession%2Creviewed%2Cid%2Cprotein_name%2Cgene_names%2Corganism_name%2Clength%2Cgo_c%2Ccc_subcellular_location%2Cft_peptide%2Cft_signal%2Cft_transit&format=tsv")
  namOUT = paste0(loc,"/",tolower(pId),".tsv")
  curl_download(namIN,namOUT)
}


# Gets proteins with a MTS
# Parameters: pId = proteome identifier (UPID); loc = location of the stored annotation file. Default to the current directory.
# Output: vector containing uniprot name of proteins with a MTS
get_mtsProteins <- function(pId, loc="."){
  tab = read.table(paste(loc,"/",pId,".tsv",sep=""), sep="\t", header=T, fill=T, quote="", colClass="character")
  mitoIndex = grep("Mitochondrion", tab[,"Transit.peptide"], ignore.case=TRUE)
  withMts = tab[mitoIndex, "Entry"]
  return(withMts)
}

# Retrieve protein sequences, mapping information and GO annotations
# Parameters: species = scientific name of the species of interest; loc = location of the stored files. Default to the current directory.
# Output: proteome, mapping and GO files
retrieve_data <-function(species, loc="."){
  i = is_species_available(species)
  if(length(i)>0){
    pId = get_pId(species)
    scode = get_gocode(species)
    dbFile = get_dbFile(species)
    download_proteome(pId,loc)
    download_go_annotations(scode,pId,loc)
    download_mapping(dbFile,pId,loc)
    download_seqInformation(pId, loc)
  }
  else{
    print("Error: data cannot be retrieved for this species.")
  }
}

# Get mapping between Uniprot ids and the reference DB ids: Reads the mapping file for a given species and outputs a table with the uniprotID <-> dbID correspondence
# Parameters: Species = scientific name of the species of interest; loc = location of the mapping file. Default to the current directory
# Output: Mapping table between db.ids and uniprot.ids
get_mapping <- function(species, loc="."){
  i = is_species_available(species)
  if(length(i)>0){
    pId = get_pId(species)
    db = get_db(species)
    print(db)
    if(!is.na(db)){
      filename = paste0(loc,"/",tolower(pId),".idmapping.dat.gz")
      mtry <- try(read.delim(gzfile(filename), na.strings = "", header=FALSE, comment.char = "!", sep="\t"))
      if(!inherits(mtry, "try-error")){
        mapping=read.delim(gzfile(filename), na.strings = "", header=FALSE, comment.char = "!", sep="\t")
        # we account not only for the reference DB ids but also for possible variations
        mapping = mapping[substr(mapping[,2],1,nchar(db))==db,]
        map = data.frame(
        id = as.character(mapping[,3]),
        db = as.character(mapping[,2]),
        uniprot = as.character(mapping[,1]))
        return(map)
      }
      else{
        message("Mapping file doesn't exist, please check")
      }
    }
  }
  else{
    print("Error: mapping cannot be retrieved for this species.")
  }
}

# Takes a 1:1 mapping of go.ids to items and returns a full MgsaGOSets instance. The structure of GO is gathered from GO.db. It is sufficient to specify just the directly asserted mapping (or annotation), i.e., the most specific ones. The true path rule is taken account, that is, if an item is annotated to a term then it will be also annotated to more general terms (some people prefer to say that just the transitive closure is calculated).
# Parameters: go.ids = a character vector of GO ids (GO:00001234); items = a vector of identifiers that are annotated to the term in the corresponding position of the go.ids vector.
# Output: MGSA object
createMgsaGoSets <- function(go.ids, items){
  if(length(go.ids) != length(items)){
    stop("Arguments go.ids and items differ in length.")
  }
  require(GO.db)
  require(RSQLite)
  require(DBI)
  # Prepare the data base elements
  drv <- DBI::dbDriver("SQLite")
  annotation.file <- tempfile()
  annotation.con <- DBI::dbConnect(drv, dbname = annotation.file)
  DBI::dbWriteTable(annotation.con,"ga",data.frame(go_id=go.ids,items=items),row.names=FALSE)
  # We now attach the GO Database
  attachSQL = paste("ATTACH '", GO.db::GO_dbfile(), "' AS goDB;", sep = "")
  DBI::dbExecute(annotation.con, attachSQL)
  # We now make our call
  # Basically, we query terms of which annotated term is a offspring.
  # All those terms are also annotated to the gene. We union all sub ontologies.
  # We also need to consider the direct annotations (hence the 4th SELECT statement).
  all <- DBI::dbGetQuery(annotation.con, paste("SELECT DISTINCT ga.items AS items,go_bp_offspring._id AS id, go2.go_id AS go_id",
                                             "FROM ga,goDB.go_term,goDB.go_bp_offspring,goDB.go_term as go2",
                                             "WHERE ga.go_id = goDB.go_term.go_id AND goDB.go_term._id = goDB.go_bp_offspring._offspring_id AND goDB.go_bp_offspring._id = go2._id",
                                             "UNION SELECT DISTINCT ga.items AS items,go_cc_offspring._id AS id, go2.go_id AS go_id",
                                             "FROM ga,goDB.go_term,goDB.go_cc_offspring,goDB.go_term as go2",
                                             "WHERE ga.go_id = goDB.go_term.go_id AND goDB.go_term._id = goDB.go_cc_offspring._offspring_id AND goDB.go_cc_offspring._id = go2._id",
                                             "UNION SELECT DISTINCT ga.items AS items,go_mf_offspring._id AS id, go2.go_id AS go_id",
                                             "FROM ga,goDB.go_term,goDB.go_mf_offspring,goDB.go_term as go2",
                                             "WHERE ga.go_id = goDB.go_term.go_id AND goDB.go_term._id = goDB.go_mf_offspring._offspring_id AND goDB.go_mf_offspring._id = go2._id",
                                             "UNION SELECT DISTINCT ga.items AS items,goDB.go_term._id,goDB.go_term.go_id AS go_id FROM ga,goDB.go_term WHERE ga.go_id = goDB.go_term.go_id"))
  term.anno.db<-DBI::dbGetQuery(annotation.con,"SELECT go_id,term,definition FROM goDB.go_term");
  # Cleanup
  DBI::dbExecute(annotation.con, "DETACH goDB" )
  DBI::dbDisconnect(annotation.con)
  unlink(annotation.file)
  # Map to unique gene ids
  all.items<-factor(all$items)
  all.items.names<-as.vector(levels(all.items))
  levels(all.items)<-1:length(unique(all.items))
  sets<-split(as.integer(all.items),all$go_id)
  itemName2ItemIndex<-1:length(all.items.names)
  names(itemName2ItemIndex)<-all.items.names
  term.anno<-data.frame(row.names=term.anno.db[,1],term.anno.db[,-1])
  term.anno<-term.anno[names(sets),]
  mapping<-new("MgsaGoSets",sets=sets,itemName2ItemIndex=itemName2ItemIndex,setAnnotations=term.anno);
  return(mapping)
}

# Read a Gene Ontology annotation file (adapted from the function implemented in mgsa): Creates a MgsaGoSets using gene ontology annotations provided by a file in GAF 1.0 or 2.0 format: The function extracts from the annotation file all direct gene annotations and infers from the Gene Ontology all the indirect annotations (due to term relationships). This is done using the package \code{Go.db} which provides the ontology as a database and \code{RSQLite} for querying the database.
# Parameters: filename = The name of the Gene Ontology annotation file. It must be in the GAF 1.0 or 2.0 format. It may be gzip-compressed; evidence = \code{character} or \code{NULL}. Only annotations with evidence code in \code{evidence} are returned. If \code{NULL} (default), annotations of all evidence codes are returned; aspect = \code{character} with values in P, C or F. Only annotations of the listed GO namespaces P (biological process), F (molecular function) or C (cellular component) are returned. By default, annotations of the three namespaces are returned.
# Output: a MGSA object
readGAF <- function(filename, evidence=NULL, aspect=c("P", "F", "C")){
  require("mgsa")
  ## the column IDs of interest according to GAF 1.0 and 2.0
  db.id.col = 1
  gene.id.col = 2
  symbol.col = 3
  go.id.col = 5
  evidence.col = 7
  aspect.col = 9
  name.col = 10
  ## validity of parameters
  if( !( is.null(evidence) | is.character(evidence) ) )
    stop("evidence must be NULL or a character vector.")
  if(!all(aspect %in% c("P", "F", "C")))
    stop("aspect must be a character vector with all entries in c(\"P\", \"F\", \"C\")")
  ## reading the file
  goa = read.delim(gzfile(filename), na.strings = "", header=FALSE, comment.char = "!", sep="\t", encoding = "utf-8", quote="")#allowEscapes=TRUE)
  ## remove associations with NOT qualifiers
  goa <- goa[goa$V4 != "NOT" | is.na(goa$V4) > 0,]
  ## replacing the NAs in the gene names by some string to avoid deleting them
  if(length(levels(goa[,name.col]))==0){goa[,name.col] = "no_name"}
  else{goa[,name.col] = factor(goa[,name.col], levels = levels(addNA(goa[,name.col])), labels = c(levels(goa[,name.col]), "no_name"), exclude = NULL)}
  goa = na.omit(
    data.frame (
      db.ids = goa[,db.id.col],
      go.ids = goa[,go.id.col],
      gene.ids = goa[, gene.id.col],
      evidence.code = goa[, evidence.col],
      symbol = goa[, symbol.col],
      name = goa[, name.col],
      aspect.code = goa[,aspect.col]
    )
  )
  goa <- goa[goa$aspect.code %in% aspect, ]
  if(!is.null(evidence))
    goa <- goa[goa$evidence.code %in% evidence, ]
  if(nrow(goa)==0){
    warning("No genes with annotations. Are the evidence codes too restrictive?")
    return( new("MgsaGoSets") )
  }
  sets = createMgsaGoSets(go.ids=goa$go.ids, items=goa$gene.ids)
  item.annot <- unique(goa[, c("db.ids","gene.ids", "symbol","name")])
  # if(any(duplicated(item.annot$gene.ids))) stop("At least one DB object ID has multiple DB object symbols or names in gene ontology annotation file.")
    sets@itemAnnotations <- data.frame(
    # row.names = item.annot[,"gene.ids"],
    db = as.character(item.annot[, "db.ids"]),
    symbol = as.character(item.annot[, "symbol"]),
    name = as.character(item.annot[, "name"])
  )
  sets@itemAnnotations <- sets@itemAnnotations[names(sets@itemName2ItemIndex),,drop=FALSE]
  return(sets)
}

# Create a mapping between uniprot Ids and gene classes: reads a multi-fasta file containing the proteome of a species of interest and derives some gene classification based on the amino acid in second position (by default), or directly a file containing gene classes. It outputs a vector where each element is a class and each element name is the Uniprot id of the corresponding gene.
# Parameters: species = scientific name of the species of interest; pos = position of the amino acid of interest. Defaults to 2; filterTr = boolean indicating whether TrEMBL entries should be filtered out; classFile = a 4-column csv file containing information to classify genes. The first column lists the uniprot ids, the second column the gene symbols (usage names), the third column the classes and the fourth the db.ids corresponding to the same format as the one used in GO annotations; sep = character seperating the fields in the classFile. Default to ","; loc = location of the stored data files. Default to the current directory.
# Output: a data frame with 3 columns, the gene identifiers the gene symbols and the gene classes.
map_uniprot_classes<-function(species, pos=2, filterTr=TRUE, classFile="", sep=",", loc="."){
  i = is_species_available(species)
  if(length(i)>0){
    pId = get_pId(species)
    if(classFile==""){
      # determine the classes based on protein sequences and create the mapping
      classFile = paste0(loc,"/",tolower(pId),".fasta")
      map = extract_letter(tolower(pId),pos,filterTr,loc=loc)
    }
    else{
      if(file.exists(classFile)){
        # directly read the map from a user-provided file
        map = read.table(classFile,colClass="character",sep=sep)
      }
      else{
        print("The class file does not exist.")
        map = -1
      }
    }
    return(map)
  }
  else{
    print("Error: data cannot be retrieved for this species.")
  }
}

# Create a mapping between reference database Ids, uniprot Ids and gene classes: Takes as input a map between uniprot Ids and classes and augments the map by adding identifiers from the reference database of the species of interest
# Parameters: species = scientific name of the species of interest; map = table giving a mapping between uniprot Ids and gene classes, as output by map_uniprot_classes; loc = location of the stored file. Default to the current directory.
# Output: A table with uniprot.ids, db.ids and gene classes
map_refdb_uniprot_classes <- function(species, map, loc="."){
  pId = get_pId(species)
  dbFile = species_map[which(tolower(species_map[,"pId"])==pId), "dbfile"]
  # If mapping file exists
  if(!is.na(dbFile)){
    # get the mapping between uniprots ids and ref DB ids (regular and also variations)
    map_id_uniprot = get_mapping(species, loc)
    # get the gene class for each entry in the mapping table -- uniprot ids without a class will issue a NA
    tab = merge(map, map_id_uniprot, by.x=1, by.y=3, all.x=T)
    # Delete the last column of tab, containing the database name
    tab = tab[,1:4]
    # Reorder tab and assign new colnames
    tab = tab[,c(4,1,3,2)]
    colnames(tab) = c("db.ids", "uniprot.ids", "classes", "symbols")
  }
  else{
    # If dbFile does not exist and db is UniProtKB, mapping table does not need to show db.ids
    if(!is.na(get_db(species)) & get_db(species) == "UniProtKB"){
      db.ids = rep(NA, times=nrow(map))
      tab = cbind(db.ids, uniprot.ids=map[,"uniprot.ids"], classes=map[,"aa"], symbols=map[,"symbols"])
    }
    # Else if no dbFile and no db, get manually created mapping tables that are loaded with the package
    else{
      if(pId == get_pId("Aspergillus nidulans")) map_id_uniprot = AN_mappingTable
      else if(pId == get_pId("Pseudomonas aeruginosa")) map_id_uniprot = PA_mappingTable
      tab = merge(map, map_id_uniprot, by.x=1, by.y=1, all.x=T)
      tab = tab[,c(4,1,3,2)]
      colnames(tab) = c("db.ids", "uniprot.ids", "classes", "symbols")
    }
  }
  return(tab)
}

# Read gene classes and GO annotations: Reads GO annotations from a GAF file and gene classes (by default based on the second amino acids in gene proteic sequences), and outputs a list with 4 elements: a vector containing the gene classes ("fac") and 3 MgsaSet objects (from the mgsa package) containing GO annotations of the 3 types ("C" for cellular component, "P" for biological process and "F" for molecular function).
# Parameters: species = scientific name of the species of interest; pos = position of the amino acid of interest. Defaults to 2; filterTr = boolean indicating whether TrEMBL entries should be filtered out; classFile = an optional 3-column file containing information to classify genes. The first column lists the gene uniprot.ids, the second one their names, the third one their classes, and the fourth one the db.ids. Default to empty string; sep = character separating the fields in the classFile. Default to ","; loc = location of the stored data files. Default to the current directory.
# Output: a list in which the first object is a mapping table between ids, gene names and gene classes, and the three next objeects are MGSA objects containing GO annotations for the go types C, P and F
treat_data<-function(species, pos=2, filterTr=TRUE, classFile="", sep=",", loc="."){
  i = is_species_available(species)
  if(length(i)>0){
    pId = get_pId(species)
    res = list()
    res[["classes"]] = map_refdb_uniprot_classes(species, map_uniprot_classes(species, pos, filterTr, classFile, sep, loc), loc)
    if(length(res[["classes"]])>1){
      goFile = paste0(loc,"/",tolower(pId),".gaf.gz")
      if(file.exists(goFile)){
        for(a in c("C","P","F")){
          res[[a]]=readGAF(goFile,aspect=a)}
        return(res)}
      else{
        print("Error. No GO annotations provided.")}
    }
    else{
      print("Error. No genes provided.")}
  }
  else{
    print("Error: data cannot be retrieved for this species.")
  }
}

# Gets genes contained in a go term
# Parameters: species = prefix or name of the species of interest; data = object created by the function treat_data; goTerm = name of a go
# Output: a vector with the uniprot name of the genes in a given go term
getGenesInGo <- function(species, data, goTerm){
  for(i in names(data)[-1]){
    if(goTerm %in% attributes(data[[i]])[["setAnnotations"]][,"term"]){
      att = attributes(data[[i]])
      break
    }
  }
  tab = att[["setAnnotations"]]
  goID = rownames(tab[which(tab[,"term"]==goTerm),])
  geneIndex = att[["sets"]][[goID]]
  genes = names(att[["itemName2ItemIndex"]])[geneIndex]
  indTab = which(data[["classes"]][,"db.ids"] %in% genes | data[["classes"]][,"uniprot.ids"] %in% genes, arr.ind=T)
  genesUniprot = unique(data[["classes"]][indTab, "uniprot.ids"])
  return(genesUniprot)
}

# Hypergeometric test returning a P-value that is set positive in case of enrichment and negative in case of depletion
hgt <- function(hitInSample,hitInPop,sampleSize,popSize){
  reshyper=NULL
  failInPop=popSize-hitInPop
  if(sampleSize>0){
    if(hitInSample/sampleSize>hitInPop/popSize){
      reshyper = phyper(hitInSample-1, hitInPop, failInPop, sampleSize, lower.tail= FALSE)
      reshyper = ifelse(reshyper<=1*10^-323, 1*10^-323, reshyper)
    }
    else{
      reshyper = -phyper(hitInSample, hitInPop, failInPop, sampleSize, lower.tail= TRUE)
      reshyper = ifelse(reshyper>=-1*10^-323 | reshyper==0, -1*10^-323, reshyper)
    }
  }
  else{reshyper=1}
  return(reshyper)
}

## COFRADIC analyses

# Function to arrange data (removal of percentage signs, replacements of "," by "."), and replace 0 by 1 to allow computation of ratios
# Parameters: tab = dataset of cofradic data; columns = index of columns to rearrange
# Output: same table as in entry but with rearranged columns: numeric format without "%" symbols
arrange_perc <- function(tab, columns){
  tab = as.data.frame(tab)
  for(i in columns){
    tab[,i] = sapply(tab[,i], function(x)ifelse(endsWith(x, "%"), substr(x, 1, nchar(x)-1), x), USE.NAMES=F)
    tab[,i] = gsub(",", ".", tab[,i])
    tab[,i] = suppressWarnings(as.numeric(tab[,i]))
    # tab[which(tab[,i]==0),i] = 1
  }
  return(tab)
}

# Replace invalid uniprot ID by valid ones
# Parameters: species = name of species (3 first letters minimum); tab = cofradic dataset; loc = location of proteome file and file containing invalid names
# Output: Same table as in entry with invalid names replaced by their corresponding current name
change_names <- function(species, tab, loc="."){
  # Proteome
  pId = get_pId(species)
  seqs = readAAStringSet(paste(loc, "/", pId, ".fasta", sep=""))
  names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
  # Peptides for which there is no correspondence in the proteome
  missing = setdiff(unique(tab[,"accession"]), names(seqs))
  missing = missing[missing != ""]
  # Table of invalid names
  inval = read.table(paste(loc, "/", "invalidNames.txt", sep=""), sep="\t", header=F, colClass="character")
  # Change names
  # for(i in missing) tab[which(tab[,"accession"]==i),"accession"] = inval[which(inval[,1]==i),2]
  tab[,"accession"] = sapply(tab[,"accession"], function(x)ifelse(x %in% missing, inval[which(inval[,1]==x),2], x))
  return(tab)
}

# Function to combine several subsets of proteins, calculating the mean of acetylation for peptides appearing in several datasets, and removing those peptides if their difference of acetylation between datasets is greater than 20%
# Parameters: species = name of species (minimum three first letters); myListTab = list of tables to combine, must relate to the same species; fileName = name of the output file containing number of peptides according to the number of datasets they appear in; loc = location of the file containing invalid names and their corresponding right name
# Output: Table generated from the combination of data, in which each line corresponds to a peptide and the percentage of acetylation associated is the mean acetylation calculated from several datasets; file containing number and proportion of peptides according to the number of datasets they appear in
combine_data <- function(species, myListTab, fileName, loc){
  # Select sequence of peptides for which acetylation was mesured in WT cells
  listTab = lapply(myListTab, function(x)x[which(!is.na(x[,"acwt"])),])
  allPeptides = unique(unlist(sapply(listTab, function(x)x[,"sequence"])))
  # Count the number of datasets a peptide appears in
  nbTabs = length(listTab)
  count = c()
  for(i in allPeptides){
    count = c(count, length(c(1:nbTabs)[sapply(listTab, function(x, i)i %in% x[,"sequence"], i)]))
  }
  names(count) = allPeptides
  # Save number and proportion of peptides according to the number of datasets they are in
  countAll = cbind(names(table(count)), table(count), round(prop.table(table(count))*100, digits=1))
  colnames(countAll) = c("nbOfDatasets", "nbOfProteins", "propOfProteins")
  write.table(countAll, paste(fileName, "_countPeptides.txt", sep=""), sep="\t", quote=F, row.names=F, col.names=T)
  # Keep multiple measures of acetylation only if the difference between them is lower than 20%, and compute mean acetylations
  means = c()
  remove = c()
  for(i in allPeptides){
    acValues = unlist(sapply(listTab, function(x)if(i %in% x[,"sequence"]) x[which(x[,"sequence"]==i),"acwt"]))
    if(length(acValues)==1) means = c(means, acValues)
    else{
      acValues = unlist(sapply(listTab, function(x)if(i %in% x[,"sequence"]) x[which(x[,"sequence"]==i),"acwt"]))
      toTest = combn(1:length(acValues), 2, simplify=F)
      dif = c()
      for(j in 1:length(toTest)) dif = c(dif, abs(acValues[toTest[[j]][1]] - acValues[toTest[[j]][2]]))
      if(all(dif>=20)) remove = c(remove, i)
      means = c(means, mean(acValues))
    }
  }
  names(means) = allPeptides
  # Combine all tables after keeping only columns of interest
  completeTab = lapply(listTab, function(x)x[,c("accession", "sequence", "start", "P1", "P2", "acwt")])
  completeTab = do.call(rbind, completeTab)  
  completeTab = completeTab[which(!duplicated(completeTab[,"sequence"])),]
  completeTab[,"acwt"] = sapply(1:nrow(completeTab), function(x)means[completeTab[x,"sequence"]])
  completeTab = change_names(species, completeTab, loc)
  write.table(completeTab, paste(fileName, "_combinedData.txt", sep=""), sep="\t", quote=F, row.names=F, col.names=T)
  return(completeTab)
}

# Function to compare position 2 frequencies in cofradic sample and in the proteome
# Parameters: species = name of species (3 first letters minimum); filterTr = if true, filter proteome to remove entries that were generated by automatic translation; tab = cofradic dataset; fileName = name of output files; loc = location of proteome file 
# Output: table containing numbers and proportions of amino acids at position 2 in cofradic data and in the proteome, and corresponding graphs
cofradic_to_proteome <- function(species, filterTr=T, tab, fileName, loc="."){
  # Read proteome data and filter proteome by removing proteins obtained from automatic translation by EMBL
  pId = get_pId(species)
  seqs = readAAStringSet(paste(loc, "/", pId, ".fasta", sep=""))
  if(filterTr){
    sel = startsWith(names(seqs), "sp")
    seqs = seqs[sel]
  }
  names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
  # Cofradic
  subTab = tab[which(!duplicated(tab[,"accession"])),]
  cofradic = table(sapply(1:nrow(subTab), function(x)ifelse(subTab[x,"start"]==1, subTab[x,"P2"], subTab[x,"P1"])))
  # Count amino acids at position 2
  proteome = table(substr(as.character(seqs),2,2))
  cofradic[setdiff(names(proteome), names(cofradic))] = 0
  cofradic = cofradic[names(proteome)]
  # Hypergeometric test
  popSize = length(seqs)
  sampleSize = sum(cofradic)
  pvalues = c()
  scores = c()
  for(i in names(proteome)){
    hitInSample = cofradic[i]
    hitInPop = proteome[i]
    pvalues[i] = hgt(hitInSample, hitInPop, sampleSize, popSize)
    scores[i] = logpvalue(hgt(hitInSample, hitInPop, sampleSize, popSize))
  }
  # Table with all information
  result = cbind(nbCofradic=cofradic, nbProteome=proteome, ratio=cofradic/proteome, freqCofradic=prop.table(cofradic), freqProteome=prop.table(proteome), pvalues, scores)
  result = result[order(result[,"nbProteome"], decreasing=T),]
  write.table(result, paste(fileName, ".txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  # Trace frequencies comparison
  forBarplot = cbind(cofradic=result[,"freqCofradic"]*100, proteome=result[,"freqProteome"]*100)
  forBarplot = melt(forBarplot)
  colnames(forBarplot) = c("nter", "data", "value")
  forBarplot[,"nter"] = factor(forBarplot[,"nter"], levels=rownames(result))
  forBarplot[,"data"] = factor(forBarplot[,"data"], levels=c("cofradic", "proteome"))
  p = ggplot(forBarplot, aes(x=nter, y=value, fill=data)) +
  geom_bar(stat="identity", position="dodge", color="black", width=0.7) +
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  labs(x="Pos2", y="Percentage") + # ggtitle("Comparison of amino acids frequencies at position 2 in cofradic data and in the proteome") + 
  theme_classic() + theme(axis.text=element_text(size=12, face="bold"))
  png(paste(fileName, "_frequencies.png", sep=""), height=500, width=800)
  print(p)
  dev.off()
  # Trace numbers comparison
  numbers = cbind(cofradic=result[,"nbCofradic"], proteome=result[,"nbProteome"]-result[,"nbCofradic"])
  forBarplot2 = melt(numbers)
  colnames(forBarplot2) = c("nter", "data", "value")
  forBarplot2[,"nter"] = factor(forBarplot2[,"nter"], levels=rownames(result))
  forBarplot2[,"data"] = factor(forBarplot2[,"data"], levels=c("proteome", "cofradic"))
  p = ggplot(forBarplot2, aes(x=nter, y=value, fill=data)) +
  geom_bar(stat="identity", position="stack", color="black", width=0.7) +
  labs(x="Pos2", y="Nb of proteins") + # ggtitle("Comparison of amino acids frequencies at position 2 in cofradic data and in the proteome") + 
  theme_classic() + theme(axis.text=element_text(size=12, face="bold"))
  png(paste(fileName, "_numbers.png", sep=""), height=500, width=800)
  print(p)
  dev.off()
  return(result)
}

# Generates a barplot showing acetylation according to met processing by considering major or minor acetylation (meaning respectively ac>=50% or <50%)
# Parameters: tab = table resulting from combining cofradic datasets; partial = value to separate major from minor acetylation, default to 50; fileName = name of output files
# output: tables containing percentage of proteins undergoing met processing or acetylation according to their residue at position 2
show_detailedNacetylome <- function(tab, threshAc=10, partial=90, fileName){
  # Order amino acids
  # orderAa = c("S", "T", "A", "G", "V", "P", "C", "D", "E", "N", "Q", "F", "L", "I", "W", "M", "Y", "K", "H", "R", "tot")
  # Colors
  colRgb = list(rouge.brique=c(255,91,91), vert.fonce=c(0,189,85), vert.clair=c(147,208,125), rouge.fonce=c(145,50,50), gris=c(200,200,200))
  myCol = sapply(colRgb, function(x)rgb(x[1], x[2], x[3], maxColorValue=255))
  ## Percentage of met cleavage
  metCleavage = c()
  total = c()
  for(i in aminoAcids()){
    total[i] = nrow(tab[which(tab[,"start"]==1 & tab[,"P2"]==i | tab[,"start"]==2 & tab[,"P1"]==i),])
    metCleavage[i] = nrow(tab[which(tab[,"start"]==2 & tab[,"P1"]==i),])
  }
  total["tot"] = sum(total)
  metCleavage["tot"] = sum(metCleavage)
  percMetCleavage = metCleavage / total * 100
  percMetConservation = 100 - percMetCleavage
  ratios = percMetCleavage / percMetConservation
  ratios = ratios[!is.na(ratios)]
  ratios = ratios[order(ratios, decreasing=F)]
  newOrder = c(setdiff(names(ratios), "tot"), "tot")
  perc = c(percMetCleavage, percMetConservation)
  metConservation = total - metCleavage
  nb = c(metCleavage, metConservation)
  total = rep(total, times=2)
  metProcessing = rep(c("metCleavage", "metConserv"), each=21)
  nter = rep(names(metCleavage), times=2)
  minmax = t(sapply(1:length(nb), function(x)if(total[x]!=0) binom.test(nb[x], total[x])$conf.int else c(NA, NA)))
  colnames(minmax) = c("min", "max")
  # Keep results
  result = cbind(nbMetCleaved=metCleavage, nbMetConserved=total-metCleavage, nbTotal=total, freqMetCleaved=metCleavage/total, minIntConf=minmax[,"min"], maxIntConf=minmax[,"max"])
  result = result[order(result[,"freqMetCleaved"], decreasing=T),]
  result = result[c(setdiff(rownames(result), "tot"), "tot"),]
  write.table(result, paste(fileName, "_metProcessing.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  # Table to draw the barplot
  minmax = minmax * 100
  toPlot = as.data.frame(cbind(nter, metProcessing, total, perc, min=minmax[,1], max=minmax[,2]))
  toPlot = toPlot[which(toPlot[,"nter"] %in% newOrder),]
  toPlot[,3:6] = apply(toPlot[,3:6], c(1,2), as.numeric)
  toPlot[,"nter"] = factor(toPlot[,"nter"], levels=newOrder)
  toPlot[,"metProcessing"] = factor(toPlot[,"metProcessing"], levels=c("metCleavage", "metConserv"))
  toPlot[which(is.na(toPlot[,"perc"])), "perc"] = 0
  # Graphic
  pMet = ggplot(toPlot, aes(x=nter, y=perc, fill=metProcessing)) +
  geom_bar(stat="identity", position="dodge", color="black") +
  scale_fill_manual(values=as.character(myCol[c("vert.fonce", "rouge.fonce")]), labels=c("metCleavage", "metConserv")) +
  # geom_errorbar(aes(ymin=min, ymax=max), color="black", position=position_dodge(width=0.9), width=0.2) +
  geom_text(aes(label=total, group=metProcessing, y=0), vjust=1, size=3, color="black") +
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  theme_classic() + labs(x="Nter", y="Percentage") + ggtitle("Met processing according to residue at position 2")
  # Same figure with only one bar per residue
  toPlot[,"nter"] = factor(toPlot[,"nter"], levels=rev(newOrder))
  toPlot[,"metProcessing"] = factor(toPlot[,"metProcessing"], levels=rev(c("metCleavage", "metConserv")))
  p = ggplot(toPlot, aes(x=nter, y=perc, fill=metProcessing)) +
  geom_bar(stat="identity", position="stack", color="black") +
  scale_fill_manual(values=as.character(myCol[c("gris", "vert.fonce")]), labels=c("metConserv", "metCleavage")) +
  geom_text(aes(label=total, group=metProcessing, y=0), vjust=1, size=3, color="black") +
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  theme_classic() + labs(x="Nter", y="Percentage") + ggtitle("Met processing according to residue at position 2")
  png(paste(fileName, "_metCleavage.png", sep=""), height=500, width=800)
  print(p)
  dev.off()
  # Same figure with error bars
  toPlot[which(toPlot[,"metProcessing"]=="metConserv"), "min"] = NA
  toPlot[which(toPlot[,"metProcessing"]=="metConserv"), "max"] = NA
  p = ggplot(toPlot, aes(x=nter, y=perc, fill=metProcessing)) +
  geom_bar(stat="identity", position="stack", color="black") +
  scale_fill_manual(values=as.character(myCol[c("gris", "vert.fonce")]), labels=c("metConserv", "metCleavage")) +
  geom_errorbar(aes(ymin=min, ymax=max), color="black", width=0.2, na.rm=T) +
        geom_text(aes(label=total, group=metProcessing, y=0), vjust=1, size=3, color="black") +
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  theme_classic() + labs(x="Nter", y="Percentage") + ggtitle("Met processing according to residue at position 2")
  png(paste(fileName, "_metCleavage_errorBars.png", sep=""), height=500, width=800)
  print(p)
  dev.off()
  ## Percentage of acetylation according to N-terminus
  withMetComplete = c()
  withMetPartial = c()
  withoutMetComplete = c()
  withoutMetPartial = c()
  totalWithMet = c()
  totalWithoutMet = c()
  for(i in aminoAcids()){
    totalWithMet[i] = nrow(tab[which(tab[,"start"]==1 & tab[,"P2"]==i),])
    withMetComplete[i] = nrow(tab[which(tab[,"start"]==1 & tab[,"P2"]==i & tab[,"acwt"]>=partial),])
    withMetPartial[i] = nrow(tab[which(tab[,"start"]==1 & tab[,"P2"]==i & tab[,"acwt"]>=threshAc & tab[,"acwt"]<partial),])
    totalWithoutMet[i] = nrow(tab[which(tab[,"start"]==2 & tab[,"P1"]==i),])
    withoutMetComplete[i] = nrow(tab[which(tab[,"start"]==2 & tab[,"P1"]==i & tab[,"acwt"]>=partial),])
    withoutMetPartial[i] = nrow(tab[which(tab[,"start"]==2 & tab[,"P1"]==i & tab[,"acwt"]>=threshAc & tab[,"acwt"]<partial),])
  }
  totalWithMet["tot"] = sum(totalWithMet); withMetComplete["tot"] = sum(withMetComplete); withMetPartial["tot"] = sum(withMetPartial)
  withMetAcTot = withMetComplete + withMetPartial
  minmaxWithMet = t(sapply(1:length(withMetAcTot), function(x)if(totalWithMet[x]!=0) binom.test(withMetAcTot[x], totalWithMet[x])$conf.int else c(NA, NA)))
  totalWithoutMet["tot"] = sum(totalWithoutMet); withoutMetComplete["tot"] = sum(withoutMetComplete); withoutMetPartial["tot"] = sum(withoutMetPartial)
  withoutMetAcTot = withoutMetComplete + withoutMetPartial
  minmaxWithoutMet = t(sapply(1:length(withoutMetAcTot), function(x)if(totalWithoutMet[x]!=0) binom.test(withoutMetAcTot[x], totalWithoutMet[x])$conf.int else c(NA, NA)))
  # Keep results
  resultWithoutMet = cbind(nbTotal=totalWithoutMet, nbAcComplete=withoutMetComplete, nbAcPartial=withoutMetPartial, nbAcTot=withoutMetAcTot, freqAcComplete=withoutMetComplete/totalWithoutMet, freqAcPartial=withoutMetPartial/totalWithoutMet, freqAcTot=withoutMetAcTot/totalWithoutMet, min=minmaxWithoutMet[,1], max=minmaxWithoutMet[,2])
  resultWithMet = cbind(nbTotal=totalWithMet, nbAcComplete=withMetComplete, nbAcPartial=withMetPartial, nbAcTot=withMetAcTot, freqAcComplete=withMetComplete/totalWithMet, freqAcPartial=withMetPartial/totalWithMet, freqAcTot=withMetAcTot/totalWithMet, min=minmaxWithMet[,1], max=minmaxWithMet[,2])
  rownames(resultWithMet) = paste("M", rownames(resultWithMet), sep="")
  resultTot = rbind(resultWithoutMet, resultWithMet)
  write.table(resultTot, paste(fileName, "_nacetylome.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  # keep = cbind(complete=round(withoutMetComplete/totalWithoutMet*100, digits=1), partial=round(withoutMetPartial/totalWithoutMet*100, digits=1))
  # write.table(keep[newOrder,], paste(fileName, "_withoutMet.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  # keep = cbind(complete=round(withMetComplete/totalWithMet*100, digits=1), partial=round(withMetPartial/totalWithMet*100, digits=1))
  # write.table(keep[newOrder,], paste(fileName, "_withMet.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  # Preparation of columns
  perc = c(withoutMetComplete/totalWithoutMet*100, withMetComplete/totalWithMet*100, withoutMetPartial/totalWithoutMet*100, withMetPartial/totalWithMet*100)
  nb = c(withoutMetComplete, withMetComplete, withoutMetPartial,  withMetPartial)
  total = rep(c(totalWithoutMet, totalWithMet), times=2)
  metProcessing = rep(rep(c("metCleav", "metCons"), each=21), times=2)
  nter = rep(c(aminoAcids(), "tot"), times=4)
  acStatus = rep(c("Com", "Par"), each=42)
  modif = paste(metProcessing, acStatus, sep="")
  # Table to draw the barplot
  toPlot2 = as.data.frame(cbind(nter, metProcessing, acStatus, modif, total, perc))
  toPlot2 = toPlot2[which(toPlot2[,"nter"] %in% newOrder),]
  toPlot2[,5:6] = apply(toPlot2[,5:6], c(1,2), as.numeric)
  toPlot2[,"nter"] = factor(toPlot2[,"nter"], levels=newOrder)
  toPlot2[,"metProcessing"] = factor(toPlot2[,"metProcessing"], levels=c("metCleav", "metCons"))
  toPlot2[,"modif"] = factor(toPlot2[,"modif"], levels=c("metConsPar", "metCleavPar", "metConsCom", "metCleavCom"))
  toPlot2[which(is.na(toPlot2[,"perc"])), "perc"] = 0
  pAc = ggplot(toPlot2, aes(x=metProcessing, y=perc, fill=modif)) +
  geom_bar(stat="identity", position="stack", color="black") +
  scale_fill_manual(values=as.character(myCol[c("rouge.brique", "vert.clair", "rouge.fonce", "vert.fonce")]), labels=c("metConsPar", "metCleavPar", "metConsCom", "metCleavCom")) +
  facet_wrap(~nter, nrow=1, strip.position="bottom") +
  geom_text(aes(label=total, group=metProcessing, y=0), vjust=1, size=2.7, color="black") +
  labs(x="Nter", y="Percentage") + ggtitle("N-acetylome") +
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  theme_classic() + theme(axis.text.x=element_blank(), strip.text.x=element_text(size=10, vjust=0.5), strip.background=element_blank())
  # Save
  listGraphs = list(met=pMet, ac=pAc)
  myPlots = ggarrange(plotlist=listGraphs, ncol=1, nrow=2, common.legend=FALSE)
  ggexport(myPlots, filename=paste(fileName, "_barplots.png", sep=""), height=500, width=900)
  # return(list(met=toPlot, ac=toPlot2))
}

# Count proteins with the same profile
# Parameters: tab = entry table; start = column with start position; ac = column with acetylation values in cells expressing a NAT, logratio = column with log2 ratios ac in cells expressing vs lacking a NAT
# Output: A table with the number of proteins with same profiles and the coordonates of associated dots on a scatterplot
count_sameProfiles <- function(tab, start, ac, logratio){
  result = rbind(
  c("withMetNoAc", nrow(tab[which(tab[,start]==1 & tab[,ac]==1 & tab[,logratio]==0),]), "red", 2, 0),
  c("withMetFullAc", nrow(tab[which(tab[,start]==1 & tab[,ac]==100 & tab[,logratio]==0),]), "red", 100, 0),
  c("withMetLostAc", nrow(tab[which(tab[,start]==1 & tab[,ac]==100 & tab[,logratio]==log2(100)),]), "red", 100, log2(100)),
  c("withoutMetNoAc", nrow(tab[which(tab[,start]==2 & tab[,ac]==1 & tab[,logratio]==0),]), "green", 0, 0),
  c("withoutMetFullAc", nrow(tab[which(tab[,start]==2 & tab[,ac]==100 & tab[,logratio]==0),]), "green", 97, 0),
  c("withoutMetLostAc", nrow(tab[which(tab[,start]==2 & tab[,ac]==100 & tab[,logratio]==log2(100)),]), "green", 97, log2(100)))
  colnames(result) = c("nter", "number", "color", "x", "y")
  return(as.data.frame(result))
}

# Function to visualize the impact of a NAT deletion on proteins acetylation on a dotplot
# Parameters: tab = table containing cofradic data related to a given NAT; ac = name of the column containing percentages of acetylation in wild type cells; delta = name of the column containing percentages of acetylation in delta cells; thresh = threshold of log2(acetylation WT / acetylation delta), set to identify NAT targets; threshAc = threshold of acetylation above which we consider a protein to be acetylated; nter = if nter of peptides should be displayed on the graph; fileName = name of the output file
# Output: File containing a dotplot showing for each peptides in the data log2(ac WT / ac delta) according to ac WT
show_natDeletion <- function(tab, ac, delta, thresh=2, threshAc=10, nter=FALSE, fileName){
  # Keep only peptides for which the values of interest are present
  tab = tab[which(!is.na(tab[,ac]) & !is.na(tab[,delta])),]
  # Replace 0 by 1 to compute ratios
  for(i in c(ac, delta)) tab[which(tab[,i]==0),i] = 1
  # Measure of logRatios of acetylation
  tab = cbind(tab, logratio=log2(tab[,ac] / tab[,delta]))
  write.table(tab, paste(fileName, "_targetsAc_details.txt", sep=""), sep="\t", quote=F, row.names=F)
  # Colors
  colRgb = list(rouge.brique=c(255,91,91), vert.fonce=c(0,189,85))
  myCol = sapply(colRgb, function(x)rgb(x[1], x[2], x[3], maxColorValue=255))
  # Plot logratios according to acetylation in cells expressing a NAT
  png(paste(fileName, "_targets_dotplot.png", sep=""), height=500, width=800)
  par(las=1)
  plot(tab[which(tab[,"start"]==1),ac], tab[which(tab[,"start"]==1),"logratio"], xlab="NAT ac", ylab="log2 ac", xlim=c(0,100), ylim=c(min(tab[,"logratio"], na.rm=T), max(tab[,"logratio"], na.rm=T)), col=myCol["rouge.brique"], pch=16)
  points(tab[which(tab[,"start"]==2),ac], tab[which(tab[,"start"]==2),"logratio"], col=myCol["vert.fonce"], pch=16)
  abline(h=thresh, lty=3)
  text(100, thresh+0.2, paste(nrow(tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc),]), "/", nrow(tab), sep=""))
  abline(v=threshAc, lty=3)
  # Add number of proteins with the same profile
  add = count_sameProfiles(tab, "start", ac, "logratio")
  add[,"color"] = sapply(add[,"color"], function(x)ifelse(x=="red", myCol["rouge.brique"], myCol["vert.fonce"]))
  for(col in c("x", "y")) add[,col] = as.numeric(add[,col])
  for(i in 1:nrow(add)){
    if(add[i,"number"]>1 & add[i,"y"]==0){
      points(add[i,"x"], add[i,"y"], col=add[i,"color"], pch=16, cex=3)
      text(add[i,"x"], add[i,"y"]+0.1, add[i,"number"], cex=0.7, pos=3)
    }
    else if(add[i,"number"]>1 & add[i,"x"]!=0){
      points(add[i,"x"], add[i,"y"], col=add[i,"color"], pch=16, cex=3)
      text(add[i,"x"], add[i,"y"]-0.1, add[i,"number"], cex=0.7, pos=1)
    }
  }
  # Add N-termini, optional
  if(nter){
    myPoints = tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc), c(ac, "logratio", "sequence", "start")]
    myPoints[,"sequence"] = sapply(1:nrow(myPoints), function(x)ifelse(myPoints[x,"start"]==1, substr(myPoints[x,"sequence"],1,2), substr(myPoints[x,"sequence"],1,1)))
    text(myPoints[,ac]+1, myPoints[,"logratio"], myPoints[,"sequence"], cex=0.7, pos=2)
  }
  grid(col="lightgray")
  legend("topleft", legend=c("Met", "Without met"), col=myCol[c("rouge.brique", "vert.fonce")], pch=16)
  dev.off()
}

# Function determining peptides for which acetylation is dependent on a given NAT and showing the percentage of these peptides that is acetylated in the combined data
# Parameters: completeTab = table containing combined cofradic data; ac = name of the column containing percentages of acetylation in wild type cells; delta = name of the column containing percentages of acetylation in delta cells; ectopic = must be set to true if a NAT is expressed in another organism; thresh = threshold of log2(acetylation WT / acetylation delta), set to identify NAT targets; threshAc = threshold of acetylation above which we consider a protein to be acetylated; partial = value to separate major from minor acetylation, default to 50; rm1 = remove N-termini that occurred only once among targets; errorBars = if true, errorBars are displayed; fileName = name of the output file
# Output: Barplot showing percentage of peptides acetylated whose acetylation was attributed to a given NAT
show_targets <- function(completeTab, tab, ac, delta, ectopic=F, thresh=2, threshAc=10, partial=90, rm1=F, errorBars=T, title=NULL, fileName){
  # Keep only peptides for which the values of interest are present
  tab = tab[which(!is.na(tab[,ac]) & !is.na(tab[,delta])),]
  for(i in c(ac, delta)) tab[which(tab[,i]==0),i] = 1
  # Measure of logRatios of acetylation
  tab = cbind(tab, logratio=log2(tab[,ac] / tab[,delta]))
  if(ac == "hNatA") targets = tab[which((tab[,"logratio"]>=thresh & tab[,ac]>=threshAc) | startsWith(tab[,"sequence"], "V")),]
  else targets = tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc),]
  if(nrow(targets) != 0){
    nter = sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1)))
    tabNterTargets = table(nter)
    tabNterTargets = c(total=sum(tabNterTargets), tabNterTargets)
    if(ac == "hNatA") tabNterTargets["V"] = 0
    write.table(tabNterTargets, paste(fileName, "_targetsAc_nter.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=F)
    nter = unique(sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1))))
    if(ac == "hNatB" & delta == "yNatBd") nter = c("MD", "ME", "MN", "MQ")
    if(ac == "hNatC" & delta == "yNatCd") nter = c("MF", "ML", "MY", "MI", "MM")
    if(ac == "acwt" & delta == "yNatCd") nter = c("MF", "ML", "MY", "MI", "MM", "MK", "MS", "MV")
    starts = table(targets[,"start"])
    mostStarts = names(starts)[which.max(starts)]
    if(mostStarts==1) nter = nter[nchar(nter)==2] else nter = nter[nchar(nter)==1]
    if(rm1) nter = nter[nter %in% names(tabNterTargets)[tabNterTargets > 1]]
    # Trace ridge line plots
    nterTargets = sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1)))
    targets = targets[which(nterTargets %in% nter),]
    nterOthers = sapply(1:nrow(tab), function(x)ifelse(tab[x,"start"]==1, substr(tab[x,"sequence"],1,2), substr(tab[x,"sequence"],1,1)))
    others = tab[which(nterOthers %in% nter & !tab[,"sequence"] %in% targets[,"sequence"]),]
    forGraph = rbind(targets, others)
    # Determine order
    complete = c()
    total = c()
    for(i in nter[nter != "M"]){
      complete[i] = nrow(targets[which(startsWith(targets[,"sequence"], i) & targets[,"acwt"]>=partial),])
      total[i] = nrow(targets[which(startsWith(targets[,"sequence"], i)),])
    }
    # Treat the case of M at position 2
    if(any(nter == "M")){
      complete["M"] = nrow(targets[which(targets[,"start"]==2 & targets[,"P1"]=="M" & targets[,"acwt"]>=partial),])
      total["M"] = nrow(targets[which(targets[,"start"]==2 & targets[,"P1"]=="M"),])
    }
    completeAc = complete/total*100
    myOrder = names(completeAc)[order(completeAc, decreasing=T)]
    if(ac == "hNatB" & delta == "yNatBd") myOrder = c("MD", "ME", "MN", "MQ")
    if(ac == "hNatC" & delta == "yNatCd") myOrder = c("MF", "ML", "MY", "MI", "MM")
    if(ac == "acwt" & delta == "yNatCd") myOrder = c("MF", "ML", "MY", "MI", "MM", "MK", "MS", "MV")
    # Data to trace the graphs
    colnam1 = ac
    colnam2 = delta
    toPlot = as.data.frame(cbind(nter=substr(forGraph[,"sequence"], 1, unique(nchar(nter))), ac=forGraph[,colnam1], color=c(rep("#FF3300", times=nrow(targets)), rep("#000000", times=nrow(others)))))
    toPlot[,"ac"] = as.numeric(toPlot[,"ac"])
    toPlot[,"nter"] = factor(toPlot[,"nter"], levels=rev(myOrder))
    if(ac == "hNatA") toPlot[which(as.character(toPlot[,"nter"]) == "V"), "color"] = "#000000"
    toPlot[,"color"] = factor(toPlot[,"color"], levels=c("#FF3300", "#000000"))
    p1 = ggplot(toPlot, aes(x=ac, y=nter, group=nter)) +
    geom_density_ridges(bandwidth=8, scale=0.8) +
    geom_density_ridges(bandwidth=8, scale=0.8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size=1.3) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    scale_fill_manual(values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#FF3300", "#000000")) +
    theme_ridges() +  
    # theme(legend.position = "none", axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    labs(title=colnam1, x="N-ter", y="acetylation")
    # labs(title=colnam1)
    p1Thresh = ggplot(toPlot, aes(x=ac, y=nter, group=nter)) +
    geom_density_ridges(bandwidth=8, scale=0.8) +
    geom_density_ridges(bandwidth=8, scale=0.8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size=1.3) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    scale_fill_manual(values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#FF3300", "#000000")) +
    geom_vline(xintercept = 10, linetype = "solid", color = "black") +
    geom_vline(xintercept = 90, linetype = "solid", color = "black") +
    theme_ridges() +  
    # theme(legend.position = "none", axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    labs(title=colnam1, x="N-ter", y="acetylation")
    # labs(title=colnam1)
    toPlot2 = as.data.frame(cbind(nter=substr(forGraph[,"sequence"], 1, unique(nchar(nter))), ac=forGraph[,colnam2], color=c(rep("#FF3300", times=nrow(targets)), rep("#000000", times=nrow(others)))))
    toPlot2[,"ac"] = as.numeric(toPlot2[,"ac"])
    toPlot2[,"nter"] = factor(toPlot2[,"nter"], levels=rev(myOrder))
    if(ac == "hNatA") toPlot2[which(as.character(toPlot2[,"nter"]) == "V"), "color"] = "#000000"
    toPlot2[,"color"] = factor(toPlot2[,"color"], levels=c("#FF3300", "#000000"))
    p2 = ggplot(toPlot2, aes(x=ac, y=nter, group=nter)) +
    geom_density_ridges(bandwidth=8, scale=0.8) +
    geom_density_ridges(bandwidth=8, scale=0.8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size = 1.3) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    scale_fill_manual(values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#FF3300", "#000000")) +
    theme_ridges() +  
    # theme(legend.position = "none", axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    labs(title=colnam1, x="N-ter", y="acetylation")
    # labs(title=colnam1)
    p2Thresh = ggplot(toPlot2, aes(x=ac, y=nter, group=nter)) +
    geom_density_ridges(bandwidth=8, scale=0.8) +
    geom_density_ridges(bandwidth=8, scale=0.8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1, point_size=1.3) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    scale_fill_manual(values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#FF3300", "#000000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#FF3300", "#000000")) +
    geom_vline(xintercept = 10, linetype = "solid", color = "black") +
    geom_vline(xintercept = 90, linetype = "solid", color = "black") +
    theme_ridges() +  
    # theme(legend.position = "none", axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    labs(title=colnam1, x="N-ter", y="acetylation")
    # labs(title=colnam1)
    # Save
    listGraphs = list(graph1=p1, graph2=p2)
    myPlots = ggarrange(plotlist=listGraphs, ncol=2, nrow=1, common.legend=FALSE)
    ggexport(myPlots, filename=paste(fileName, "_targets_ridge.png", sep=""), height=500, width=800)
    listGraphs = list(graph1=p1Thresh, graph2=p2Thresh)
    myPlots = ggarrange(plotlist=listGraphs, ncol=2, nrow=1, common.legend=F)
    ggexport(myPlots, filename=paste(fileName, "_targets_ridgeThresh.png", sep=""), width=800, height=500)
    if(!ectopic){
      nb = c()
      complete = c()
      total = c()
      for(i in nter){
        nb[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,ac]>=threshAc),])
        complete[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,ac]>=partial),])
        total[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i)),])
      }
      perc = nb/total*100
      completeAc = complete/total*100
      partialAc = perc-completeAc
      minmax = t(sapply(1:length(nb), function(x)if(total[x]!=0) binom.test(nb[x], total[x])$conf.int else c(NA, NA)))
      colnames(minmax) = c("min", "max")
      keep = as.data.frame(cbind(nter, nb, total, completeAc=complete/total, partialAc=(nb-complete)/total, totalAc=nb/total, minmax))
      # Order by percentage of complete acetylation
      keep = keep[order(keep[,"completeAc"], decreasing=T),]
      myOrder = keep[,"nter"]
      minmax = minmax * 100
      toPlot = as.data.frame(cbind(
       nter = rep(nter, times=2),
       min = c(minmax[,"min"], rep(NA, times=length(nter))),
       max = c(minmax[,"max"], rep(NA, times=length(nter))),
      perc = c(completeAc, partialAc),
      ac = rep(c("complete", "partial"), each=length(nter))))
      for(i in 2:4) toPlot[,i] = as.numeric(toPlot[,i])
      toPlot[,"nter"] = factor(toPlot[,"nter"], levels=myOrder)
      toPlot[,"ac"] = factor(toPlot[,"ac"], levels=c("partial", "complete"))
      p = ggplot(toPlot, aes(x=nter, y=perc, fill=ac)) +
      geom_bar(stat="identity", position="stack", color="black") +
      scale_fill_manual(values=c("yellow", "darkorange"), labels=c("partial", "complete")) +
      geom_text(aes(label=rep(total, times=2), group=ac, y=0), vjust=1, size=2.7, color="black") +
      labs(x="Nter", y="Percentage") + 
      scale_y_continuous(breaks=seq(0,100,by=10)) +
      theme_classic()
      if(errorBars) p = p + geom_errorbar(aes(ymin=min, ymax=max), color="black", width=0.2, na.rm=T)
      if(!is.null(title)) p = p + ggtitle(title)
      png(paste(fileName, "_targetsAc.png", sep=""), height=500, width=300)
      print(p)
      dev.off()
      write.table(keep, paste(fileName, "_targetsAc.txt", sep=""), sep="\t", quote=F, row.names=F)
      # Trace ridge line plot
      subTab = completeTab[which(substr(completeTab[,"sequence"], 1, unique(nchar(nter))) %in% nter),]
      toPlot2 = as.data.frame(cbind(nter=substr(subTab[,"sequence"], 1, unique(nchar(nter))), ac=subTab[,ac]))
      toPlot2[,"ac"] = as.numeric(toPlot2[,"ac"])
      toPlot2[,"nter"] = factor(toPlot2[,"nter"], levels=rev(myOrder))
      # Graphic
      p = ggplot(toPlot2, aes(x=ac, y=nter)) +
      geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
      scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
      theme_ridges() +
      # labs(title="Distribution of acetylations", x="N-ter", y="Acetylation")
      png(paste(fileName, "_targetsAc_ridgeLinePlot_jittered.png", sep=""), height=500, width=500)
      print(p)
      dev.off()
      # Graphic with vertical thresholds
      p = ggplot(toPlot2, aes(x=ac, y=nter)) +
      geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
      scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
      geom_vline(xintercept=10, linetype="solid", color="black") +
      geom_vline(xintercept=90, linetype="solid", color="black") +
      theme_ridges() +
      # labs(title="Distribution of acetylations", x="N-ter", y="Acetylation")
      png(paste(fileName, "_targetsAc_ridgeLinePlot_jitteredThresh.png", sep=""), height=500, width=500)
      print(p)
      dev.off()
    }
    return(toPlot)
  }
  else print("No targets found with this threshold")
}

# Function determining peptides for which acetylation is dependent on a given NAT and showing the percentage of these peptides that is acetylated in the combined data
# Parameters: completeTab = table containing combined cofradic data; tab = cofradic dataset; ac = name of the column containing percentages of acetylation in wild type cells; delta = name of the column containing percentages of acetylation in delta cells; tabEcto = cofradic dataset associated with the same NAT expressed in another species; acEcto = name of the column containing percentages of acetylation in cells ectopically expressing the NAT; deltaEcto = name of the column containing percentages of acetylation in delta cells; thresh = threshold of log2(acetylation WT / acetylation delta), set to identify NAT targets; threshAc = threshold of acetylation above which we consider a protein to be acetylated; partial = value to separate major from minor acetylation, default to 50; rm1 = remove N-termini that occurred only once among targets; errorBars = if true, errorBars are displayed; fileName = name of the output file
# Output: Barplot showing percentage of peptides acetylated whose acetylation was attributed to a given NAT
show_targets_humanInYeast <- function(completeTab, tab, ac, delta, tabEcto, acEcto, deltaEcto, thresh=2, threshAc=10, partial=90, rm1=F, errorBars=T, title=NULL, fileName){
  nter = c()
  tabNter = c()
  mostStarts = c()
  # Look for targets in human first
  tab = tab[which(!is.na(tab[,ac]) & !is.na(tab[,delta])),]
  for(i in c(ac, delta)) tab[which(tab[,i]==0),i] = 1
  tab = cbind(tab, logratio=log2(tab[,ac] / tab[,delta]))
  targets = tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc),]
  if(nrow(targets) != 0){
    nter = sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1)))
    tabNterTargets = table(nter)
    tabNter = tabNterTargets
    tabNterTargets = c(total=sum(tabNterTargets), tabNterTargets)
    write.table(tabNterTargets, paste(fileName, "_targetsAc_nter.txt", sep=""), sep="\t", quote=F, row.names=T, col.names=F)
    nter = unique(sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1))))
    if(nrow(targets) > 10){
      starts = table(targets[,"start"])
      mostStarts = names(starts)[which.max(starts)]
    }
  }
  else print(paste("No targets found with this threshold in", delta, "cells", sep=" "))
  # Then look for targets in the other species following ectopic expression
  tabEcto = tabEcto[which(!is.na(tabEcto[,acEcto]) & !is.na(tabEcto[,deltaEcto])),]
  for(i in c(acEcto, deltaEcto)) tabEcto[which(tabEcto[,i]==0),i] = 1
  tabEcto = cbind(tabEcto, logratio=log2(tabEcto[,acEcto] / tabEcto[,deltaEcto]))
  targetsEcto = tabEcto[which(tabEcto[,"logratio"]>=thresh & tabEcto[,acEcto]>=threshAc),]
  if(nrow(targetsEcto) != 0){
    nterEcto = sapply(1:nrow(targetsEcto), function(x)ifelse(targetsEcto[x,"start"]==1, substr(targetsEcto[x,"sequence"],1,2), substr(targetsEcto[x,"sequence"],1,1)))
    tabEctoNterTargets = table(nterEcto)
    tabNter = c(tabNter, tabEctoNterTargets)
    nterEcto = unique(sapply(1:nrow(targetsEcto), function(x)ifelse(targetsEcto[x,"start"]==1, substr(targetsEcto[x,"sequence"],1,2), substr(targetsEcto[x,"sequence"],1,1))))
    nter = unique(c(nter, nterEcto))
    if(length(mostStarts) == 0){
      starts = table(targetsEcto[,"start"])
      mostStarts = names(starts)[which.max(starts)]
    }
    # Select nter of interest by removing non canonical nter or possibly those that appeared only once among targets
    if(mostStarts==1) nter = nter[nchar(nter)==2] else nter = nter[nchar(nter)==1]
    if(rm1) nter = nter[nter %in% names(tabNter)[tabNter > 1]]
    nb = c()
    complete = c()
    total = c()
    for(i in nter){
      nb[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,ac]>=threshAc),])
      complete[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,ac]>=partial),])
      total[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i)),])
    }
    perc = nb/total*100
    completeAc = complete/total*100
    partialAc = perc-completeAc
    minmax = t(sapply(1:length(nb), function(x)if(total[x]!=0) binom.test(nb[x], total[x])$conf.int else c(NA, NA)))
    colnames(minmax) = c("min", "max")
    keep = as.data.frame(cbind(nter, nb, total, completeAc=complete/total, partialAc=(nb-complete)/total, totalAc=nb/total, minmax))
    # Order by percentage of complete acetylation
    keep = keep[order(keep[,"completeAc"], decreasing=T),]
    myOrder = keep[,"nter"]
    minmax = minmax * 100
    toPlot = as.data.frame(cbind(
     nter = rep(nter, times=2),
     min = c(minmax[,"min"], rep(NA, times=length(nter))),
     max = c(minmax[,"max"], rep(NA, times=length(nter))),
    perc = c(completeAc, partialAc),
    ac = rep(c("complete", "partial"), each=length(nter))))
    for(i in 2:4) toPlot[,i] = as.numeric(toPlot[,i])
    toPlot[,"nter"] = factor(toPlot[,"nter"], levels=myOrder)
    toPlot[,"ac"] = factor(toPlot[,"ac"], levels=c("partial", "complete"))
    p = ggplot(toPlot, aes(x=nter, y=perc, fill=ac)) +
    geom_bar(stat="identity", position="stack", color="black") +
    scale_fill_manual(values=c("yellow", "darkorange"), labels=c("partial", "complete")) +
    geom_text(aes(label=rep(total, times=2), group=ac, y=0), vjust=1, size=2.7, color="black") +
    labs(x="Nter", y="Percentage") + 
    scale_y_continuous(breaks=seq(0,100,by=10)) +
    theme_classic()
    if(errorBars) p = p + geom_errorbar(aes(ymin=min, ymax=max), color="black", width=0.2, na.rm=T)
    if(!is.null(title)) p = p + ggtitle(title)
    png(paste(fileName, "_targetsAc.png", sep=""), height=500, width=300)
    print(p)
    dev.off()
    write.table(keep, paste(fileName, "_targetsAc.txt", sep=""), sep="\t", quote=F, row.names=F)
    # Trace ridge line plot
    subTab = completeTab[which(substr(completeTab[,"sequence"], 1, unique(nchar(nter))) %in% nter),]
    toPlot2 = as.data.frame(cbind(nter=substr(subTab[,"sequence"], 1, unique(nchar(nter))), ac=subTab[,ac]))
    toPlot2[,"ac"] = as.numeric(toPlot2[,"ac"])
    toPlot2[,"nter"] = factor(toPlot2[,"nter"], levels=rev(myOrder))
    # Graphic
    p = ggplot(toPlot2, aes(x=ac, y=nter)) +
    geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    theme_ridges() +
    # labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
    png(paste(fileName, "_ridgeLinePlot_jittered.png", sep=""), height=800, width=500)
    print(p)
    dev.off()
    # Graphic
    p = ggplot(toPlot2, aes(x=ac, y=nter)) +
    geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    geom_vline(xintercept=10, linetype="solid", color="black") +
    geom_vline(xintercept=90, linetype="solid", color="black") +
    theme_ridges() +
    # labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
    png(paste(fileName, "_ridgeLinePlot_jitteredThresh.png", sep=""), height=800, width=500)
    print(p)
    dev.off()
    return(nter)
  }
  else print(paste("No targets found with this threshold in", delta, "cells or in", deltaEcto, "cells", sep=" "))
}

# Treat n-termini that were not attributed to a NAT
# Parameters: completeTab = table containing combined cofradic data; ntersToTreat = nters to represent; ntersWhite = nters to represent in white on density ridge plot; nat = name of NAT (determines order of amino acids); threshAc = threshold of acetylation above which we consider a protein to be acetylated; partial = value to separate major from minor acetylation, default to 50; errorBars = if true, errorBars are displayed; fileName = name of the output file
# Output: Graphs showing percentage of proteins with given N-ter that are acetylated
treat_otherNter <- function(completeTab, ntersToTreat, ntersWhite=NULL, nat=NULL, threshAc=10, partial=90, errorBars=T, title=NULL, fileName){
  nb = c()
  complete = c()
  total = c()
  if(!is.null(ntersWhite)) nter = c(ntersToTreat, ntersWhite)
  else nter = ntersToTreat
  for(i in nter[nter != "M"]){
    nb[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,"acwt"]>=threshAc),])
    complete[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,"acwt"]>=partial),])
    total[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i)),])
  }
  # Treat the case of M at position 2
  if(any(nter == "M")){
    nb["M"] = nrow(completeTab[which(completeTab[,"start"]==2 & completeTab[,"P1"]=="M" & completeTab[,"acwt"]>=threshAc),])
    complete["M"] = nrow(completeTab[which(completeTab[,"start"]==2 & completeTab[,"P1"]=="M" & completeTab[,"acwt"]>=partial),])
    total["M"] = nrow(completeTab[which(completeTab[,"start"]==2 & completeTab[,"P1"]=="M"),])
  }
  perc = nb/total*100
  completeAc = complete/total*100
  partialAc = perc-completeAc
  minmax = t(sapply(1:length(nb), function(x)if(total[x]!=0) binom.test(nb[x], total[x])$conf.int else c(NA, NA)))
  colnames(minmax) = c("min", "max")
  keep = as.data.frame(cbind(nter, nb, total, completeAc=complete/total, partialAc=(nb-complete)/total, totalAc=nb/total, minmax))
  # Order by percentage of complete acetylation
  keep = keep[order(keep[,"completeAc"], decreasing=T),]
  if(!is.null(nat)){
    if(nat == "NatA") myOrder = c("S", "A", "T", "G", "V")
    if(nat == "NatB") myOrder = c("MD", "ME", "MN", "MQ", "MH")
    if(nat == "NatC") myOrder = c("MF", "MY", "ML", "MM", "MI", "MK", "MS", "MV")
    if(nat == "othersYeast") myOrder = c("P", "C", "MT", "MP", "MA", "MG")
    if(nat == "othersHuman") myOrder = c("P", "C", "MT", "MP", "MA", "MG", "MC")
  }
  else myOrder = keep[,"nter"]
  minmax = minmax * 100
  toPlot = as.data.frame(cbind(
   nter = rep(nter, times=2),
   min = c(minmax[,"min"], rep(NA, times=length(nter))),
   max = c(minmax[,"max"], rep(NA, times=length(nter))),
   perc = c(completeAc, partialAc),
   ac = rep(c("complete", "partial"), each=length(nter))))
  for(i in 2:4) toPlot[,i] = as.numeric(toPlot[,i])
  toPlot[,"nter"] = factor(toPlot[,"nter"], levels=myOrder)
  toPlot[,"ac"] = factor(toPlot[,"ac"], levels=c("partial", "complete"))
  p = ggplot(toPlot, aes(x=nter, y=perc, fill=ac)) +
  geom_bar(stat="identity", position="stack", color="black") +
  scale_fill_manual(values=c("yellow", "darkorange"), labels=c("partial", "complete")) +
  geom_text(aes(label=rep(total, times=2), group=ac, y=0), vjust=1, size=2.7, color="black") +
  labs(x="Nter", y="Percentage") + 
  scale_y_continuous(breaks=seq(0,100,by=10)) +
  theme_classic()
  if(errorBars) p = p + geom_errorbar(aes(ymin=min, ymax=max), color="black", width=0.2, na.rm=T)
  if(!is.null(title)) p = p + ggtitle(title)
  png(paste(fileName, "_targetsAc.png", sep=""), height=500, width=300)
  print(p)
  dev.off()
  write.table(keep, paste(fileName, "_targetsAc.txt", sep=""), sep="\t", quote=F, row.names=F)
  # Trace ridge line plot
  subTab = c()
  for(i in nter[nchar(nter) == 2]) subTab = rbind(subTab, completeTab[which(substr(completeTab[,"sequence"], 1, 2) == i & completeTab[,"start"]==1),])
  for(i in nter[nchar(nter) == 1 & nter != "M"]) subTab = rbind(subTab, completeTab[which(substr(completeTab[,"sequence"], 1, 1) == i & completeTab[,"start"]==2),])
  if(any(nter == "M")) subTab = rbind(subTab, completeTab[which(completeTab[,"start"]==2 & completeTab[,"P1"]=="M"),])
  subTab = subTab[which(subTab[,"start"]=="1" & subTab[,"P1"]=="M" | subTab[,"start"]=="2"),]
  toPlot2 = as.data.frame(cbind(nter=sapply(1:nrow(subTab), function(x)ifelse(subTab[x,"start"]==1, substr(subTab[x,"sequence"],1,2), substr(subTab[x,"sequence"],1,1))), ac=subTab[,"acwt"]))
  if(!is.null(ntersWhite)){
    colorNter = sapply(toPlot2[,"nter"], function(x)if(x %in% ntersWhite) "white" else "gray")
    toPlot2 = cbind(toPlot2, colorNter)
  }
  toPlot2[,"ac"] = as.numeric(toPlot2[,"ac"])
  toPlot2[,"nter"] = factor(toPlot2[,"nter"], levels=rev(myOrder))
  # Graphic
  p = ggplot(toPlot2, aes(x=ac, y=nter))
  if(!is.null(ntersWhite)){
    p = p + geom_density_ridges(aes(fill=colorNter), bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
    scale_fill_manual(values = c("gray", "white")) +
    scale_discrete_manual(aesthetics = "fill", values = c("gray", "white"))
  }
  else p = p + geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") 
  p = p + scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
  theme_ridges() + theme(legend.position = "none") +
  # labs(title="Distribution of acetylations", x="N-ter", y="Acetylation")
  png(paste(fileName, "_targetsAc_ridgeLinePlot_jittered.png", sep=""), height=500, width=500)
  print(p)
  dev.off()
  # Graphic
  p = ggplot(toPlot2, aes(x=ac, y=nter))
  if(!is.null(ntersWhite)){
    p = p + geom_density_ridges(aes(fill=colorNter), bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") +
    scale_fill_manual(values = c("gray", "white")) +
    scale_discrete_manual(aesthetics = "fill", values = c("gray", "white"))
  }
  else p = p + geom_density_ridges(bandwidth=8, jittered_points=TRUE, point_shape=16, point_size=1.3, color="black") 
  p = p + scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
  geom_vline(xintercept=10, linetype="solid", color="black") +
  geom_vline(xintercept=90, linetype="solid", color="black") +
  theme_ridges() + theme(legend.position = "none") +
  # labs(title="Distribution of acetylations", x="N-ter", y="Acetylation")
  png(paste(fileName, "_targetsAc_ridgeLinePlot_jitteredThresh.png", sep=""), height=500, width=500)
  print(p)
  dev.off()
}

# Trace ridge line plot showing ectopic acetylation
# Parameters: completeTab = table containing combined cofradic data; tab = cofradic dataset; ac = name of the column containing percentages of acetylation in wild type cells; delta = name of the column containing percentages of acetylation in delta cells; thresh = threshold of log2(acetylation WT / acetylation delta), set to identify NAT targets; threshAc = threshold of acetylation above which we consider a protein to be acetylated; fileName = name of the output file
# Output: Graphs showing percentage of proteins with given N-ter that are acetylated
show_ectopicAc <- function(completeTab, tab, ac, delta, thresh=2, threshAc=10, fileName){
  # Keep only peptides for which the values of interest are present
  tab = tab[which(!is.na(tab[,ac]) & !is.na(tab[,delta])),]
  for(i in c(ac, delta)) tab[which(tab[,i]==0),i] = 1
  # Measure of logRatios of acetylation
  tab = cbind(tab, logratio=log2(tab[,ac] / tab[,delta]))
  targets = tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc),]
  if(nrow(targets) != 0){
    nter = unique(sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1))))
    # Select proteins with the N-ter of interest 
    if(unique(nchar(nter))==1) myStart = 2 else myStart = 1
    subTab = completeTab[which(substr(completeTab[,"sequence"], 1, unique(nchar(nter))) %in% nter & completeTab[,"start"] == myStart),]
    total = c()
    complete = c()
    for(i in nter){
      complete[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i) & completeTab[,"acwt"]>=90),])
      total[i] = nrow(completeTab[which(startsWith(completeTab[,"sequence"], i)),])
    }
    perc = complete/total
    myOrder = names(perc)[order(perc, decreasing=T)]
    onlyTargets = subTab[which(subTab[,"sequence"] %in% targets[,"sequence"]),]
    onlyTargets[,"acwt"] = sapply(onlyTargets[,"sequence"], function(x)targets[which(targets[,"sequence"]==x), ac])
    subTab = subTab[which(!subTab[,"sequence"] %in% targets[,"sequence"]),]
    toPlot = as.data.frame(cbind(nter=substr(subTab[,"sequence"], 1, unique(nchar(nter))), ac=subTab[,"acwt"], color=rep("#000000", times=nrow(subTab))))
    toPlot2 = as.data.frame(cbind(nter=substr(onlyTargets[,"sequence"], 1, unique(nchar(nter))), ac=onlyTargets[,"acwt"], color=rep("#FF0000", times=nrow(onlyTargets))))
    combined = rbind(toPlot, toPlot2)
    combined[,"ac"] = as.numeric(combined[,"ac"])
    combined[,"nter"] = factor(combined[,"nter"], levels=rev(myOrder))
    combined[,"color"] = as.character(combined[,"color"])
    # Graphic
    p = ggplot(combined, aes(x = ac, y = nter, group = nter)) +
    geom_density_ridges(bandwidth=8) +
    geom_density_ridges(bandwidth=8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1) +
    scale_fill_manual(values = c("#000000", "#FF0000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#000000", "#FF0000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#000000", "#FF0000")) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    theme_ridges() +  theme(legend.position = "none") +
    # labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
	   png(paste(fileName, "_targetsAc_ridgeLinePlot_jittered.png", sep=""), height=500, width=500)
    print(p)
    dev.off()
    # Graphic
    p = ggplot(combined, aes(x = ac, y = nter, group = nter)) +
    geom_density_ridges(bandwidth=8) +
    geom_density_ridges(bandwidth=8, aes(point_color=color, point_fill=color), point_shape=16, alpha = 0, color = NA, jittered_points = TRUE, point_alpha = 1) +
    scale_fill_manual(values = c("#000000", "#FF0000")) +
    scale_discrete_manual(aesthetics = "point_color", values = c("#000000", "#FF0000")) +
    scale_discrete_manual(aesthetics = "point_fill", values = c("#000000", "#FF0000")) +
    scale_x_continuous(limits=c(-30, 130), breaks=c(0,50,100)) +
    geom_vline(xintercept = 10, linetype = "solid", color = "black") +
    geom_vline(xintercept = 90, linetype = "solid", color = "black") +
    theme_ridges() +  theme(legend.position = "none") +
    # labs(title = "Distribution of acetylations", x = "N-ter", y = "Acetylation")
	   png(paste(fileName, "_targetsAc_ridgeLinePlot_jitteredThresh.png", sep=""), height=500, width=500)
    print(p)
    dev.off()
  }
  else print("No targets found with this threshold")
}

# Create recapitulative table
# Parameters: species = name of species (3 first letters minimum); filterTr = if true, filter proteome to remove entries that were generated by automatic translation; tab = table containing combined cofradic data; ac = name of the column containing percentages of acetylation in wild type cells; threshAc = threshold of acetylation above which we consider a protein to be acetylated; partial = value to separate major from minor acetylation, default to 50; fileName = name of the output file; loc = location of the proteome file
# Output: recapitulative table
create_recapTable <- function(species, filterTr=T, tab, ac, threshAc=10, partial=90, fileName, loc="."){
  # Read proteome data and filter proteome by removing proteins obtained from automatic translation by EMBL
  pId = get_pId(species)
  seqs = readAAStringSet(paste(loc, "/", pId, ".fasta", sep=""))
  if(filterTr){
    sel = startsWith(names(seqs), "sp")
    seqs = seqs[sel]
  }
  names(seqs) = sapply(names(seqs), function(x)unlist(strsplit(x, split="\\|"))[2])
  nter = unique(sapply(1:nrow(tab), function(x)ifelse(tab[x,"start"]==1, substr(tab[x,"sequence"],1,2), substr(tab[x,"sequence"],1,1))))
  nter = nter[which(nchar(nter)==1 | nchar(nter)==2 & startsWith(nter, "M"))]
  proteome = c()
  total = c()
  nbAc = c()
  nbAcComplete = c()
  nbAcPartial = c()
  for(i in nter[nter!="M"]){
    total[i] = nrow(tab[which(startsWith(tab[,"sequence"], i)),])
    nbAc[i] = nrow(tab[which(startsWith(tab[,"sequence"], i) & tab[,ac]>=threshAc),])
    nbAcComplete[i] = nrow(tab[which(startsWith(tab[,"sequence"], i) & tab[,ac]>=partial),])
    nbAcPartial[i] = nrow(tab[which(startsWith(tab[,"sequence"], i) & tab[,ac]>=threshAc & tab[,ac]<partial),])
    if(nchar(i)!=1) proteome[i] = length(seqs[startsWith(as.character(seqs), i)]) 
    else proteome[i] = length(seqs[substr(as.character(seqs), 2, 2)==i])
  }
  if(any(nter == "M")){
    total["M"] = nrow(tab[which(tab[,"start"]==2 & startsWith(tab[,"sequence"], "M")),])
    nbAc["M"] = nrow(tab[which(tab[,"start"]==2 & startsWith(tab[,"sequence"], "M") & tab[,ac]>=threshAc),])
    nbAcComplete["M"] = nrow(tab[which(tab[,"start"]==2 & startsWith(tab[,"sequence"], "M") & tab[,ac]>=partial),])
    nbAcPartial["M"] = nrow(tab[which(tab[,"start"]==2 & startsWith(tab[,"sequence"], "M") & tab[,ac]>=threshAc & tab[,ac]<partial),])
    proteome["M"] = length(seqs[substr(as.character(seqs), 2, 2)=="M"])
  }
  minmax = t(sapply(1:length(nbAc), function(x)if(total[x]!=0) binom.test(nbAc[x], total[x])$conf.int else c(NA, NA)))
  colnames(minmax) = c("min", "max")
  myTab = cbind(nbCofradic=total, nbProteome=proteome, nbAcComplete, nbAcPartial, nbAcTot=nbAc, freqAcComplete=nbAcComplete/total, freqAcPartial=nbAcPartial/total, freqAcTot=nbAc/total, minmax)
  # Add other N-termini
  nterInProteome = unique(substr(as.character(seqs),1,2))
  add = setdiff(nterInProteome, nter)
  add = add[startsWith(add, "M")]
  tabAdd = c()
  for(i in add) tabAdd = rbind(tabAdd, c(0, length(seqs[substr(as.character(seqs),1,2)==i]), rep(0, times=ncol(myTab)-2)))
  rownames(tabAdd) = add
  myTab = rbind(myTab, tabAdd)
  # Add a column indicating if N-ter is canonical or not
  canon = c("S", "A", "T", "P", "G", "V", "C", "MD", "ME", "MN", "MQ", "MR", "MK", "MH", "ML", "MF", "MY", "MI", "MW", "MM")
  canonicalNter = sapply(rownames(myTab), function(x)if(x %in% canon) "yes" else "no", USE.NAMES=F)
  myTab = cbind(myTab, canonicalNter)
  write.table(myTab, paste(fileName, ".txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  return(myTab)
}

# Count proteins in data sets
count_newProteins <- function(species, listTab, loc){
  # Remove proteins with missing values of acetylation in wt strains
  listTab = lapply(listTab, function(x)x[which(!is.na(x[,"acwt"])),])
  # Correct names
  listTab = lapply(listTab, function(tab)change_names(species, tab, loc))
  myAccessions = c()
  keep = c()
  for(i in 1:length(listTab)){
    if(i==1){
      keep[i] = length(unique(listTab[[i]][,"accession"]))
    }
    else{
      keep[i] = length(unique(setdiff(unique(listTab[[i]][,"accession"]), myAccessions)))
    }
    myAccessions = unique(c(myAccessions, listTab[[i]][,"accession"]))
    myAccessions = myAccessions[myAccessions != ""]
  }
  names(keep) = paste("dataSet", 1:length(listTab), sep="")
  keep["total"] = length(myAccessions)
  return(keep)
}

# Count peptides that are present in both forms: 
count_bothForms <- function(completeTab, fileName){
  sequences = completeTab[,"sequence"]
  sequences[completeTab[,"start"]==2] = paste("M", sequences[completeTab[,"start"]==2], sep="")
  dup = sequences[duplicated(sequences)]
  myNters = table(substr(dup, 1, 2))
  myNters = myNters[order(myNters, decreasing=T)]
  write.table(as.matrix(myNters), paste(fileName, ".txt", sep=""), sep="\t", quote=F, col.names=F, row.names=T)
  return(as.matrix(myNters))
}

# Function to get targets
get_targets <- function(tab, ac, delta, threshAc=10, thresh=2, rm1=F, species="sac", loc="inputData"){
  tab = change_names(species, tab, loc)
  tab = tab[which(!is.na(tab[,ac]) & !is.na(tab[,delta])),]
  for(i in c(ac, delta)) tab[which(tab[,i]==0),i] = 1
  tab = cbind(tab, logratio=log2(tab[,ac] / tab[,delta]))
  targets = tab[which(tab[,"logratio"]>=thresh & tab[,ac]>=threshAc),]
  nter = unique(sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1))))
  starts = table(targets[,"start"])
  mostStarts = names(starts)[which.max(starts)]
  if(mostStarts==1) nter = nter[nchar(nter)==2] else nter = nter[nchar(nter)==1]
  if(rm1) nter = nter[nter %in% names(tabNterTargets)[tabNterTargets > 1]]
  nterTargets = sapply(1:nrow(targets), function(x)ifelse(targets[x,"start"]==1, substr(targets[x,"sequence"],1,2), substr(targets[x,"sequence"],1,1)))
  targets = unique(targets[which(nterTargets %in% nter),"accession"])
  return(targets)
}

## Sel-TRAP analyses

# Find enriched residues and compute other parameters
# Parameters: seltrap = table ff seltrap data; log2 = name of the column containing log2 values associated to a given NAT; thresh = threshold of log2 ratio to define seltrap targets; threshPval = threshold of P-value used to determine residues that are considered enriched in data compared to the proteome; limma = if yes, a filter is applied to keep only proteins for which there is a statistical difference with rpl16 IP; fileName = name of output file
# Output: A table with a line per residue indicated proportions of associated proteins in seltrap and in the proteome, and associated P-values
find_enrichedResidues_nter <- function(seltrap, log2, thresh, threshPval, limma=T, fileName){
  log2Limma = paste(log2, "limma", sep=".")
  log2Means = paste("Mean.", log2, sep="")
  result = c()
  popSize = nrow(seltrap)
  popSizeNter = length(unique(substr(seltrap[,"nter"], 1, 10)))
  for(i in aminoAcids()){
    hitInPop = nrow(seltrap[which(seltrap[,"n2"]==i),])
    hitInPopNter = length(unique(substr(seltrap[which(seltrap[,"n2"]==i), "nter"], 1, 10)))
    if(limma){
      hitInSample = nrow(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,log2Limma]=="yes" & seltrap[,"n2"]==i),])
      sampleSize = nrow(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,log2Limma]=="yes"),])
      hitInSampleNter = length(unique(substr(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,log2Limma]=="yes" & seltrap[,"n2"]==i),"nter"], 1, 10)))
      sampleSizeNter = length(unique(substr(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,log2Limma]=="yes"),"nter"], 1, 10)))
    }
    else{
      hitInSample = nrow(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,"n2"]==i),])
      sampleSize = nrow(seltrap[which(seltrap[,log2Means]>=thresh),])
      hitInSampleNter = length(unique(substr(seltrap[which(seltrap[,log2Means]>=thresh & seltrap[,"n2"]==i),"nter"], 1, 10)))
      sampleSizeNter = length(unique(substr(seltrap[which(seltrap[,log2Means]>=thresh),"nter"], 1, 10)))
    }
    pval = hgt(hitInSample, hitInPop, sampleSize, popSize)
    pvalNter = hgt(hitInSampleNter, hitInPopNter, sampleSizeNter, popSizeNter)
    score = logpvalue(pval)
    scoreNter = logpvalue(pvalNter)
    result = rbind(result, c(i, hitInSample, sampleSize, hitInPop, popSize, hitInSample/sampleSize, hitInPop/popSize, pval, score, hitInSample/hitInPop, hitInSampleNter, sampleSizeNter, hitInPopNter, popSizeNter, hitInSampleNter/sampleSizeNter, hitInPopNter/popSizeNter, pvalNter, scoreNter, hitInSampleNter/hitInPopNter))
  }
  rownames(result) = result[,1]
  result = result[,-1]
  colnames(result) = c("inSeltrap", "seltrap", "inProteome", "proteome", "percInSeltrap", "percInProteome", "pvalHgt", "scoreHgt", "percProteomeInSeltrap", "inSeltrapNter", "seltrapNter", "inProteomeNter", "proteomeNter", "percInSeltrapNter", "percInProteomeNter", "pvalHgtNter", "scoreHgtNter", "percProteomeInSeltrapNter")
  result = as.data.frame(apply(result, c(1,2), as.numeric))
  enriched = sapply(result[,"pvalHgt"], function(x)ifelse(x>=0 & x<=threshPval, "yes", "no"))
  notEnriched = rownames(result)[enriched=="no"]
  myMean = sum(result[notEnriched, "inSeltrap"]) / sum(result[notEnriched, "inProteome"])
  # myMean = mean(as.numeric(result[enriched=="no","percProteomeInSeltrap"]))
  supToMeanConta = ifelse(as.numeric(result[,"percProteomeInSeltrap"]) >= myMean, "yes", "no")
  pvalBinom = sapply(1:nrow(result), function(x)binom.test(result[x,"inSeltrap"], result[x,"inProteome"], myMean, alternative="greater")$p.value)
  scoreBinom = sapply(pvalBinom, logpvalue)
  # nter
  enrichedNter = sapply(result[,"pvalHgtNter"], function(x)ifelse(x>=0 & x<=threshPval, "yes", "no"))
  notEnriched = rownames(result)[enrichedNter=="no"]
  myMeanNter = sum(result[notEnriched, "inSeltrapNter"]) / sum(result[notEnriched, "inProteomeNter"])
  supToMeanContaNter = ifelse(as.numeric(result[,"percProteomeInSeltrapNter"]) >= myMeanNter, "yes", "no")
  pvalBinomNter = sapply(1:nrow(result), function(x)binom.test(result[x,"inSeltrapNter"], result[x,"inProteomeNter"], myMeanNter, alternative="greater")$p.value)
  scoreBinomNter = sapply(pvalBinomNter, logpvalue)
  result = cbind(result, enriched, pvalBinom, scoreBinom, supToMeanConta, enrichedNter, pvalBinomNter, scoreBinomNter, supToMeanContaNter)
  colnames(result)[colnames(result)=="supToMeanConta"] = paste("supToMean", myMean, sep=".")
  colnames(result)[colnames(result)=="supToMeanContaNter"] = paste("supToMeanNter", myMeanNter, sep=".")
  write.table(result, paste(fileName, ".txt", sep=""), sep="\t", quote=F, row.names=T, col.names=NA)
  return(result)
}

# Create frequency matrix used to generate a seq logo
# Parameters: seqs = Biostrings object containing sequences to use to create a logo; pos = vector of positions to consider; perc = sum of frequencies for which amino acids are represented (amino acids are represented while the sum of their frequency is lower than perc); ignore.pos2 = if true, only amino acids for which the sum of frequencies is lower than perc are represented, else all amino acids at this position are shown; uniqueNter = if true, frequencies are computed considering unique N-termini; lengthNter = length of the N-terminal region to consider when working with unique N-termini
# Output = matrix of frequency in which is column is a position
create_freqMatrix <- function(seqs, pos, perc, ignore.pos2, uniqueNter, lengthNter=NULL){
  if(uniqueNter) freq = compute_positionFrequencies_uniqueNter(seqs, pos=pos, lengthNter=lengthNter)[,pos]
  else freq = compute_positionFrequencies(seqs, pos=pos)[,pos]
  if(perc != 100){
    if(ignore.pos2) treatCol=c(1,3:ncol(freq)) else treatCol = 1:ncol(freq)
    for(i in treatCol){
      v = sort(freq[,i], decreasing=T)
      mySums = sapply(1:length(v), function(x)sum(v[1:x]))
      ind = which(mySums>=perc, arr.ind=T)[1]
      rem = names(v)[(ind+1):length(v)]
      freq[rem,i] = 0
    }
    colnames(freq) = NULL
  }
  freq["M", 1] = 100
  return(freq)
}

# Creates seq logo
# Parameters: seqs = Biostrings object containing sequences to use to create a logo; pos = vector of positions to consider; perc = sum of frequencies for which amino acids are represented (amino acids are represented while the sum of their frequency is lower than perc); ignore.pos2 = if true, only amino acids for which the sum of frequencies is lower than perc are represented, else all amino acids at this position are shown; uniqueNter = if true, frequencies are computed considering unique N-termini; lengthNter = length of the N-terminal region to consider when working with unique N-termini; fileName = name of output file
# Output: png file containing seq logos
create_seqLogo <- function(seqs, pos=1:6, perc=60, ignore.pos2=F, uniqueNter=T, lengthNter=10, fileName=c(), myTitle=NULL){
  mat = create_freqMatrix(seqs, pos, perc, ignore.pos2, uniqueNter, lengthNter)
  p = ggseqlogo(mat, method="custom", col_scheme="hydrophobicity")
  if(!is.null(myTitle)) p = p + ggtitle(myTitle)
  png(paste(fileName, ".png", sep=""), width=500, height=500)
  print(p)
  dev.off()
}

