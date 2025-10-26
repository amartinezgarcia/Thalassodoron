####################################################################################
#
# Phylogenetic analyses Thalassodoron bathyale
# Mercado-Salas et al.
# Script Alejandro Martinez.
# 29/04/2025
#
####################################################################################

setwd("/Users/amartinez/Dropbox/_Papers/_Suarez-Morales et al. Monstrilloida_new_family/analyses")

source("functions/DNAtoolbox.R")

# Library for tree editing
library(ape)
library(treeio)

# Libraries to access postgis
library(DBI)
library(odbc)
library(RPostgres)

# library for data analyses
library(data.table)
library(stringr)


# 
# #### (0) Select data (don't run) ------------------------------------------------------------
# 
# genes.dataset <- dbReadTable(dbConnect(RPostgres::Postgres(), dbname="stygofaunamundi_lv1"),
#                              "Phylo.genes.v2") 
# # taxa.dataset <- dbReadTable(dbConnect(RPostgres::Postgres(), dbname="stygofaunamundi_lv1"),
# #                             "Taxa.MAIN.v2")
# 
# Target.taxa <- "Monstrilloida"
# 
# 
# dataset <- genes.dataset[ which (genes.dataset$Tax.subgroup == "Monstrilloida"),]
# dataset <- dataset[ is.na (dataset$including),]
# dataset$other <- "ingroup"
# 
# outgroups <- c("KR048868","KT030271","KR049050","MF077737","DQ180338","KT209407",
#                "EF088408","DQ180337","KT209179","KT208702","AY627028","MF077739",
#                "MN831615", "MF077825", "MF077826", "MF077740", "MF077879",
#                "GU969197", "KT208837")
# 
# outgroups <- genes.dataset[ which (genes.dataset$Gen.genbank.ID %in% outgroups),]
# outgroups$other <- "outgroup"
# 
# dataset <- rbind(dataset,outgroups)
# 
# saveRDS(dataset, "monstrilloida.genes.RDS")
# 



#### Part 1 Check gene availability (Start here) ------------------------------------------------------------

dataset <- readRDS("monstrilloida.genes.RDS") #### Start from here


dataset$label <- gsub(" ", "_", paste0(dataset$Gen.genbank.ID,"|",dataset$Gen.definition), fixed = T)
dataset$label <- gsub(".", "", dataset$label, fixed = T)
dataset$label <- gsub(",", "", dataset$label, fixed = T)
dataset$label <- gsub("-", "_", dataset$label, fixed = T)

dataset$label <- gsub("_cytochrome_c_oxidase", "", dataset$label, fixed = T)
dataset$label <- gsub("_cytochrome_oxidase", "", dataset$label, fixed = T)
dataset$label <- gsub("_18S_ribosomal_RNA", "", dataset$label, fixed = T)
dataset$label <- gsub("_28S_ribosomal_RNA", "", dataset$label, fixed = T)
dataset$label <- gsub("_small_subunit", "", dataset$label, fixed = T)
dataset$label <- gsub("_subunit_I_(COI)", "", dataset$label, fixed = T)
dataset$label <- gsub("_gene_partial", "", dataset$label, fixed = T)
dataset$label <- gsub("_large_subunit_ribosomal", "", dataset$label, fixed = T)
dataset$label <- gsub("_gene", "", dataset$label, fixed = T)
dataset$label <- gsub("_cytochrome_c", "", dataset$label, fixed = T)
dataset$label <- gsub("_subunit", "", dataset$label, fixed = T)
dataset$label <- gsub("_cytochrome", "", dataset$label, fixed = T)
dataset$label <- gsub("_(COI)", "", dataset$label, fixed = T)
dataset$label <- gsub("_18S_ribosomal_RNA", "", dataset$label, fixed = T)


dataset <- dataset[c("Gen.genbank.ID",
                     "Tax.rank",
                     "Tax.name",
                     "Tax.original",
                     "Tax.subgroup",
                     "Qual.gene",
                     "Gen.sequence.raw",
                     "Gen.sequence.length",
                     "Gen.definition",
                     "Gen.isolate",
                     "Gen.voucher",
                     "label",
                     "other")]




Target.taxa <- "Monstrilloida"

nrow(dataset[ which (dataset$Tax.subgroup == "Monstrilloida"),])

nrow(dataset[ dataset$Qual.gene %in% c("COI","18SrRNA","28SrRNA") &
                dataset$Tax.subgroup == "Monstrilloida", ])

library(dplyr)
data.available <- dataset[ which (dataset$Tax.subgroup == "Monstrilloida"),] %>%
  group_by(Qual.gene) %>%
  dplyr::summarise(total = n(),
                   coverage = n()/nrow(dataset))

(data.available <- as.data.frame(data.available))


data.ranks <- dataset[ which (dataset$Tax.subgroup == "Monstrilloida"),] %>%
  group_by(Tax.rank) %>%
  dplyr::summarise(total = n())

(data.ranks <- as.data.frame(data.ranks))

data.taxa <- dataset[ which (dataset$Tax.subgroup == "Monstrilloida"),] %>%
  group_by(Tax.name) %>%
  dplyr::summarise(total = n())

(data.taxa <- as.data.frame(data.taxa))



markers <- c("18SrRNA","28SrRNA","COI") 
markers.length <- c(600,600,400) # Select the threesholds for each gene


TableS1 <- dataset

colnames(TableS1) <- c("GenBank ID", 
                       "Identification rank",
                       "Taxon formal name",
                       "Taxon operational name",
                       "Order",
                       "Marker",
                       "Sequence raw",
                       "Sequence length",
                       "GenBank definition",
                       "GenBank isolate information",
                       "GenBank voucher information",
                       "Sequence label",
                       "Comments")


# writexl::write_xlsx(TableS1, "TableS1.xlsx")

#### (1) Check gene availability ------------------------------------------------------------

for (i in 1:length(markers)) {

  this.markers <- dataset[ which (dataset$Qual.gene == markers[i]),]
  this.markers <- this.markers[this.markers$Gen.sequence.length >= markers.length[i],]
  this.markers.ali <- this.markers[c("Gen.genbank.ID", "Gen.sequence.raw")]
  seqRFLP::dataframe2fas(this.markers.ali,paste0(Target.taxa,"_",markers[i],".fas"))
  
}
rm(this.markers,this.markers.ali)


### (2) Alignments (i run them outside R) ------------------------------------------------------------------------

fastas <- list.files()
fastas <- fastas[grepl ("\\.fas$", fastas)]

dir.create("alignment", showWarnings = TRUE, recursive = FALSE, mode = "0777")

for (i in 1:length(fastas)) {
  this.aligmment <- ape::read.dna(fastas[i], format = "fasta")
  this.aligmment <- ips::mafft(this.aligmment, method='auto', options = "--adjustdirection")
  write.FASTA(this.aligmment,paste0("./alignment/",Target.taxa,"_",markers[i],"_mafft.fas"))
}



#### (2.1) Check for indels in the protein coding genes ------------------------------------
source("functions/DNAtoolbox.R")

seqs <- seq_tbl("alignment/Monstrilloida_COI_mafft_clean.fas")

seqs.checked <- check_indels(seqs, name_col = "Description", seq_col = "Sequence")


#### (2.2) Replace tails gaps by 'n' -------------------------------------------------------

source("functions/DNAtoolbox.R")

fastas <- list.files(path = "alignment")
fastas <- fastas[grepl("clean\\.fas$", fastas)]

for (i in 1:length(fastas)) {
  this.aligmment <- seq_tbl(paste0("./alignment/",fastas[i]))
  this.aligmment <- replace_tail_gaps_with_N(this.aligmment, name_col = "Description", seq_col = "Sequence")
  dataframe2fas(this.aligmment,paste0("./alignment/",Target.taxa,"_",markers[i],"_mafft_clean.fas"))
}



#### (3) Gene trees -----------------------------------------------------------------------------

## Run the trees using IQTREE



#### Add labels to 18S tree 
t18S <- read.tree("iqtree_singlemarkers/Monstrilloida_18SrRNA_MAFFT_clean.fas.contree.tre")
(t18S$tip.label)
dataset18s <- dataset[ which (dataset$Gen.genbank.ID %in% t18S$tip.label),]

setdiff(t18S$tip.label, dataset$Gen.genbank.ID)


labels18s <- dataset18s[c("Gen.genbank.ID","label")]
labels18s <- labels18s[match(t18S$tip.label, labels18s$Gen.genbank.ID), ]
labels18s <- setNames(labels18s$label, labels18s$Gen.genbank.ID)

t18S$tip.label <- labels18s[t18S$tip.label]
plot(t18S)
write.tree(t18S, file = "iqtree_singlemarkers/Monstrilloida_18S_label.tre")


#### Add labels to 28S tree 
t28S <- read.tree("iqtree_singlemarkers/Monstrilloida_28S.tre")
dataset28s <- dataset[ which (dataset$Gen.genbank.ID %in% t28S$tip.label),]

setdiff(t28S$tip.label, dataset$Gen.genbank.ID)

labels28s <- dataset28s[c("Gen.genbank.ID","label")]
labels28s <- labels28s[match(t28S$tip.label, labels28s$Gen.genbank.ID), ]
labels28s <- setNames(labels28s$label, labels28s$Gen.genbank.ID)


t28S$tip.label <- labels28s[t28S$tip.label]
plot(t28S)
write.tree(t28S, file = "iqtree_singlemarkers/Monstrilloida_28S_label.tre")



#### Add labels to COI tree 
tcoi <- read.tree("iqtree_singlemarkers/coi/Monstrilloida_COI_mafft_clean.fas.contree.tre")
datasetcoi <- dataset[ which (dataset$Gen.genbank.ID %in% tcoi$tip.label),]

base::setdiff(tcoi$tip.label, dataset$Gen.genbank.ID)

labelscoi <- datasetcoi[c("Gen.genbank.ID","label")]
labelscoi <- labelscoi[match(tcoi$tip.label, labelscoi$Gen.genbank.ID), ]

labelscoi <- setNames(labelscoi$label, labelscoi$Gen.genbank.ID)

tcoi$tip.label <- labelscoi[tcoi$tip.label]
plot(tcoi)
write.tree(tcoi, file = "iqtree_singlemarkers/Monstrilloida_coi_label.tre")

rm(labels18s,labels28s,labelscoi)


# (4) Annotating singlemarker trees ---------------------------------------------------

dataset.clean <- rbind(dataset18s,dataset28s,datasetcoi)
write.table(dataset.clean, "dataset.clean.csv", row.names = FALSE, sep = ";", dec = ".")


# (4) Building a combined tree ---------------------------------------------------


dataset.clean <- read.csv2("dataset.clean.csv")

alignments <- list.files(path="./alignment")
alignments <- alignments[grepl("clean\\.fas", alignments)]

for (i in 1:length(alignments)) {
  

dataset <- data.frame()


## Generate a table with  the metadata for all the sequences included in the alignment ##################

for (i in 1:length(alignments)) {
  
  this.ali <- seq_tbl(paste0("alignment/",alignments[i]))
  marker <- sub(".*?_","",alignments[i])
  marker <- gsub("?_.*","",marker)
  
  meta.data <- dataset.clean[dataset.clean$Gen.genbank.ID %in% this.ali$Description,]
  
  meta.data <- meta.data[c("Gen.genbank.ID","label","Gen.sequence.length","Tax.original","Qual.gene","treeID")]
  this.ann <- merge(meta.data, this.ali, by.x="Gen.genbank.ID", by.y = "Description")
  

  for (k in 1:nrow(this.ann)){
    if (!is.na(this.ann$treeID[k])){ this.ann$link[k] <- this.ann$treeID[k]
    } else {this.ann$link[k] <- this.ann$label[k]}
  }
  
  dataset <- rbind(dataset,this.ann)
  
  dataset$label <- gsub(" ","_",dataset$label)
  dataset$label <- gsub("([|_])|[[:punct:]]", "\\1", dataset$label)
  dataset$label <- as.factor(dataset$label)
  dataset$treeID <- as.factor(dataset$treeID)
  dataset$Qual.gene <- as.factor(dataset$Qual.gene)
  dataset$link <- as.factor(dataset$link)
  dataset$Tax.original <- as.factor(dataset$Tax.original)
}
rm(meta.data,this.ali,this.ann)

dataset <- dataset[order(dataset$label),]

dataset <- dataset[order(dataset$treeID),]


## Generate a table with the coverage per gene ##########################################################

library(dplyr)
(coverage <- dataset %>%
    group_by(Qual.gene) %>%
    dplyr::summarise(total = n(),
                     coverage = n()/nlevels(dataset$label)))



## Generate dataset ####################################################################################

concatenate <- data.frame()

nmarkers <- nlevels(dataset$Qual.gene)
markers <- as.vector(levels(dataset$Qual.gene))


markers.length <- vector()

for (i in 1:length(alignments)) {
  this.ali <- seq_tbl(paste0("alignment/",alignments[i]))
  this.length <-nchar(this.ali$Sequence[1])
  markers.length <- c(markers.length,this.length)
}
rm(this.length)




for (k in 1:nlevels(dataset$link)) {
  
  ### empty matrix
  concatenate1 <- as.data.frame(matrix(NA, ncol = 5+length(markers)*2))
  
  ## write column names
  colns <- vector()
  for (p in 1:length(markers)) { 
    colns1 <- vector()
    this.ID <- paste0("GenbankID_",markers[p])
    this.seq <- paste0("Sequence_",markers[p])
    colns1 <- c(this.ID,this.seq)
    colns <- c(colns,colns1)
  }
  
  ## Define the names of the colums according to your genes
  colnames(concatenate1) <- c("name",
                              colns,
                              "number.markers",
                              "marker.list",
                              "treeID",
                              "Tax.original")
  
  
  ### LOOP 1 - select the unique terminal based on its label + establish list of markers
  
  
  this.taxa <- dataset [ which (dataset$link == levels(dataset$link)[k]),]
  concatenate1$name <- this.taxa$label[1]  
  
  
  a <- paste0(levels(this.taxa$Qual.gene)[levels(this.taxa$Qual.gene) %in% this.taxa$Qual.gene])
  
  that <- vector()
  for (l in 1:length(a)) {
    this <- a[l]
    that <- paste0(that,"_",this)}
  concatenate1$marker.list <- sub("_","",that)
  
  
  concatenate1$number.markers <- length(markers[markers %in% this.taxa$Qual.gene])
  concatenate1$treeID <- this.taxa$treeID[1]
  concatenate1$Tax.original <- this.taxa$Tax.original[1]
  
  ### LOOP 2 - select the marker to fill the table
  
  for (i in 1:nmarkers) {
    
    taxa.with.marker   <- this.taxa[ which (this.taxa$Qual.gene == markers[i]), ]  
    
    ### Conditional to fill the table depending on the three conditions
    
    if (nrow(taxa.with.marker) == 0) {
      
      concatenate1[1,2*i] <- "NA"
      concatenate1[1,2*i+1] <- paste(rep("N",markers.length[i]),collapse="")
      
    } else {
      
      taxa.with.marker1 <- taxa.with.marker[which.max(taxa.with.marker$Gen.sequence.length),]
      concatenate1[1,2*i] <- taxa.with.marker1$Gen.genbank.ID
      concatenate1[1,2*i+1] <- taxa.with.marker1$Sequence
      
    }
    
  }
  concatenate <- rbind(concatenate1, concatenate) 
}

rm(concatenate1,taxa.with.marker,taxa.with.marker1,this.ali,this.taxa,k,i)


write.csv2(concatenate, paste0("Mostrilloida.csv"), row.names = F) ### This is the dataset we will work for that family



#### GENERATE CONCATENATE FASTA FILE ##################################################################

complete.names <- colnames(concatenate)[2:(ncol(concatenate)-2)]
complete.names <- complete.names[complete.names %like% "Sequence_"]

concatenate$complete <- paste0(concatenate$Sequence_18SrRNA,
                               concatenate$Sequence_28SrRNA,
                               concatenate$Sequence_COI
)

concatenate$name1 <- paste0(concatenate$name,"|",
                            concatenate$number.markers,"|",
                            concatenate$marker.list)

fasta.concatenated <- concatenate[c("name1","complete")]


seqRFLP::dataframe2fas(fasta.concatenated,paste0(Target.taxa,"_concatenate.fas"))




### GENERATE THE PARTITION FILE FOR THE ANALYSES IN RAxML #############################################

fileConn<-file(paste0("Mostrilloida_partition.txt"))

writeLines(c(paste0("DNA, 18s = 1-",markers.length[1]),
             paste0("DNA, 28S = ",markers.length[1]+1,"-",markers.length[1]+markers.length[2]),
             paste0("DNA, COI = ",markers.length[1]+markers.length[2]+1,
                    "-",markers.length[1]+markers.length[2]+markers.length[3])), 
           fileConn)
close(fileConn)






# (5) Building a combined reduced tree ---------------------------------------------------


dataset.short <- read.csv2("Mostrilloida.csv")
dataset.short <- dataset.short[ which (dataset.short$final == "yes"),]


dataset.short$complete <- paste0(dataset.short$Sequence_18SrRNA,
                                 dataset.short$Sequence_28SrRNA,
                                 dataset.short$Sequence_COI
)

dataset.short$name1 <- paste0(dataset.short$name,"|",
                              dataset.short$number.markers,"|",
                              dataset.short$marker.list)

fasta.concatenated.short <- dataset.short[c("name1","complete")]


seqRFLP::dataframe2fas(fasta.concatenated.short,paste0(Target.taxa,"_concatenate_short.fas"))





############## (6) consensus tree figure ----------------------------------------

# Packages you likely already have
library(ape)
library(phytools)   # for matchNodes()

# 1) Read trees
bayes_file <- "protocl.con.tre"                 # MrBayes consensus (PP in node labels)
ml_file    <- "RAxML_bipartitions.result.tre"   # RAxML best tree with bootstrap in node labels


bayes <- treeio::read.mrbayes("combined/mrbayes/mrbayes_short_10hrs_updated/protocl.con.tre")
bayes_phy <- as.phylo(bayes)

if (inherits(bayes, "multiPhylo")) bayes <- bayes[[1]]  # in case multiple trees

ml    <- read.tree("combined/RAxML_bipartitions.result.tre")


ml$tip.label <- gsub("|","_",ml$tip.label, fixed = T)
bayes$tip.label <- gsub("KR048783_Monstrillopsis_sp_SYB_2016_voucher_LEGO_MON010_7_3_18SrRNA_28SrRNA_COI",
                        "KR048783_Monstrillopsis_sp_SYB_2016_voucher_LEGO_MON010_7_2_18SrRNA_28SrRNA",
                        bayes$tip.label, fixed = T)

base::setdiff(bayes$tip.label, ml$tip.label)
base::setdiff(ml$tip.label, bayes$tip.label)

# 2) Make sure they have the same taxa (drop extras if any)
common <- base::intersect(bayes$tip.label, ml$tip.label)
if (length(common) < length(bayes$tip.label)) {
  bayes <- drop.tip(bayes, setdiff(bayes$tip.label, common))
}
if (length(common) < length(ml$tip.label)) {
  ml    <- drop.tip(ml, setdiff(ml$tip.label, common))
}

# 3) Match nodes between the two trees by clades
M <- phytools::matchNodes(bayes, ml)  # columns: node1 (bayes), node2 (ml)


# 4) Extract supports
#    MrBayes PP are usually in bayes$node.label (as proportions, e.g. 0.98)
pp_vec <- as.numeric(bayes$node.label)
names(pp_vec) <- as.character((Ntip(bayes)+1):(Ntip(bayes)+bayes$Nnode))

#    RAxML bipartitions: bootstrap values are in ml$node.label (typically 0–100)
bs_vec_ml <- as.numeric(ml$node.label)
names(bs_vec_ml) <- as.character((Ntip(ml)+1):(Ntip(ml)+ml$Nnode))

# 5) Transfer bootstrap to the Bayesian nodes using the mapping
bs_on_bayes <- rep(NA_real_, bayes$Nnode)
names(bs_on_bayes) <- as.character((Ntip(bayes)+1):(Ntip(bayes)+bayes$Nnode))
for (i in seq_len(nrow(M))) {
  bs_on_bayes[as.character(M[i,1])] <- bs_vec_ml[as.character(M[i,2])]
}

# 6) (Optional) write a combined tree with "PP/BS" as node labels
comb_labels <- sprintf("%s/%s",
                       ifelse(is.na(pp_vec), "", sprintf("%.2f", pp_vec)),
                       ifelse(is.na(bs_on_bayes), "", sprintf("%d", round(bs_on_bayes))))
bayes_comb <- bayes
bayes_comb$node.label <- comb_labels
write.tree(bayes_comb, file = "protocl_BayesBackbone_PP-BS.tree")

# 7) Quick base R plot: PP in black, BS in blue, both on the Bayesian topology
plot(bayes, cex = 0.6, no.margin = TRUE)
# positions: tweak adj to separate the two labels slightly
nodelabels(text = sprintf("%.2f", pp_vec),      frame = "none", cex = 0.6, adj = c( 1.1, -0.2))
nodelabels(text = sprintf("%d", round(bs_on_bayes)), frame = "none", cex = 0.6, adj = c(-0.1,  1.2), col = "blue")

# 8) Tidy table you can export if you want to inspect supports
node_tbl <- data.frame(
  node = as.integer(names(pp_vec)),
  PP   = as.numeric(pp_vec),
  BS   = as.numeric(bs_on_bayes)
)
write.csv(node_tbl, "node_supports_PP_BS.csv", row.names = FALSE)