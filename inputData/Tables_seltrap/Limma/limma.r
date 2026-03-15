 # Table des données à analyser
datai = read.table("data_microarray.txt", header = T, sep = "\t", row.names = 1,na="", dec=",", fill=T)
data = datai[,c(5,6,7,8,9,10,11,12,13,14,17,18,19,20,21)]
data = as.matrix(data)
data = suppressWarnings(apply(data, c(1,2), as.numeric))


#Design de l'experience et estimation modalités
library(limma)
design = cbind(rpl16=c(1,1,1,1,0,0,0,0,0,0,0,0,0,0,0),
               map1=c(0,0,0,0,1,1,1,0,0,0,0,0,0,0,0),
               map2=c(0,0,0,0,0,0,0,1,1,0,0,0,0,0,0),
               ard1=c(0,0,0,0,0,0,0,0,0,1,1,0,0,0,0),
               nat3=c(0,0,0,0,0,0,0,0,0,0,0,1,1,0,0),
               mak3=c(0,0,0,0,0,0,0,0,0,0,0,0,0,1,1)
              )
fit=lmFit(data, design)


##fit pour l'analyse non appariée
fit2=eBayes(fit)



#fit pour l'analyse appariées des donnée IP (ref=RPL16)

cont.matrix=makeContrasts(map1vsrpl16=map1-rpl16, map2vsrpl16=map2-rpl16,ard1vsrpl16=ard1-rpl16, nat3vsrpl16=nat3-rpl16,mak3vsrpl16=mak3-rpl16,  levels=design)
fit3=contrasts.fit(fit, cont.matrix)
fit3=eBayes(fit3)


#fonctions pour  l'analyse Limma

limmaUp<-function(fit,coeff,data,p,seuil){

allgenes.limma= topTable(fit,coef=coeff,number = nrow(data), adjust="BH")
siggenes.limma = allgenes.limma[allgenes.limma$adj.P.Val < p,]
siggenes.limma_up=siggenes.limma[siggenes.limma[,1] > seuil,]
siggenes.limma_up=siggenes.limma_up[order(siggenes.limma_up[,1],decreasing=TRUE),]

siggenes.limma_up
}

limmaDown<-function(fit,coeff,data,p,seuil){

allgenes.limma= topTable(fit,coef=coeff,number = nrow(data), adjust="BH")
siggenes.limma = allgenes.limma[allgenes.limma$adj.P.Val < p,]
siggenes.limma_up=siggenes.limma[siggenes.limma[,1] < seuil,]
siggenes.limma_up=siggenes.limma_up[order(siggenes.limma_up[,1],decreasing=TRUE),]

siggenes.limma_up
}



#Analyses non appariées

name_nonap=c("rpl16","map1","map2","ard1","nat3","mak3")
liste_nonap=NULL

for(i in 1:length(name_nonap)){
 res=limmaUp(fit2,i,data,0.05,0)
 liste_nonap=c(liste_nonap,list(res))
 names(liste_nonap)[i]=name_nonap[i]
}



#Analyses appariées

name_ap=c("map1","map2","ard1","nat3","mak3")
liste_ap=NULL

for(i in 1:length(name_ap)){
 res=limmaUp(fit3,i,data,0.05,0)
 liste_ap=c(liste_ap,list(res))
 names(liste_ap)[i]=name_ap[i]
}

#filtre 0.8

liste_fil=NULL
mean_col=c(28,29,30,31,32) #colonne de datai contenant respectivement les moyennes pour  mak1, mak2, ard1, nat3, mak3

for(i in 1:length(name_ap)){
res=datai[datai[mean_col[i]]>=0.8,]
liste_fil=c(liste_fil,list(res))
 names(liste_fil)[i]=name_ap[i]
}




#Venn diagram recoupement limma_rpl16 et filtre 0.8

library(VennDiagram)
for(i in 1:length(name_ap)){


x11()
venn.plot <- venn.diagram(
list(rownames(liste_ap[[i]]), rownames(liste_fil[[i]])),
NULL,  alpha=c(0.2,0.2), cex = 3, cat.fontface=3,
category.names=c("LIMMA_RPL16","Filtre 0.8"),
main= name_ap[i]
)


grid.draw(venn.plot)

}

#Venn disgarùù recoupement filtre 0.8 pour les map1, map2, ard1, nat3, mak3

 x11()
venn.plot <- venn.diagram(
list(rownames(liste_fil[[1]]),rownames(liste_fil[[2]]),rownames(liste_fil[[3]]),rownames(liste_fil[[4]]),rownames(liste_fil[[5]])),
NULL,  alpha=c(0.2,0.2,0.2,0.2,0.2), cex = 3, cat.fontface=3,
category.names=name_ap,
main= ""
)

grid.draw(venn.plot)

#Fichier contenant les gènes selectionné commun limma_rpl16 et filtre 0.8


  for(i in 1:length(name_ap)){
   commun=intersect(rownames(liste_ap[[i]]), rownames(liste_fil[[i]]))
   file=cbind(datai[commun,],liste_ap[[i]][commun,])
   write.table(file, file=paste(name_ap[i],"_bound_limma"), quote=FALSE, sep = "\t", row.names = TRUE, col.names = NA )
  }

#############################################################################################################################
###               Création table avec les gènes selcetionnés pour map1, map2,ard1, nat3 et mak3                                 ##
###########################################################################################################################

name_ap=c("map1","map2","ard1","nat3","mak3")     

data_map1 = read.table(paste(name_ap[1],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_map2 = read.table(paste(name_ap[2],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_ard1 = read.table(paste(name_ap[3],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_nat3 = read.table(paste(name_ap[4],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_mak3 = read.table(paste(name_ap[5],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")

name_diff1= setdiff(rownames(data_map2),rownames(data_map1))
data_common1=rbind(data_map1, data_map2[name_diff1,])

name_diff2= setdiff(rownames(data_ard1),rownames(data_common1))
data_common2=rbind(data_common1,data_ard1[name_diff2,])

name_diff3= setdiff(rownames(data_nat3),rownames(data_common2))
data_common3=rbind(data_common2,data_nat3[name_diff3,])

name_diff4= setdiff(rownames(data_mak3),rownames(data_common3))
data_common4=rbind(data_common3,data_mak3[name_diff4,])

write.table(data_common4, file="limma_complete_table", quote=FALSE, sep = "\t", row.names = TRUE, col.names = NA )

#############################################################################################################################
###               Création table avec les gènes selcetionnés pour ard1, nat3 et mak3                                 ##
###########################################################################################################################

name_ap=c("map1","map2","ard1","nat3","mak3")


data_ard1 = read.table(paste(name_ap[3],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_nat3 = read.table(paste(name_ap[4],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")
data_mak3 = read.table(paste(name_ap[5],"_bound_limma"), header = T, sep = "\t", row.names = 1,na="")

name_diff1= setdiff(rownames(data_ard1),rownames(data_nat3))
data_common1=rbind(data_nat3, data_ard1[name_diff1,])

name_diff2= setdiff(rownames(data_mak3),rownames(data_common1))
data_common2=rbind(data_common1,data_mak3[name_diff2,])



write.table(data_common2, file="limma_complete_table_Nat", quote=FALSE, sep = "\t", row.names = TRUE, col.names = NA )