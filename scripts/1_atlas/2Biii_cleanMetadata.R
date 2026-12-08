colStudy = c("#B3E2CD", "#FDCDAC", "#CBD5E8", "royalblue", "violetred", "darkorange","limegreen","olivedrab","mediumpurple2")
colStudy = c("#B3E2CD", "#FDCDAC", "#CBD5E8", "#4169E1", "#D02090", "#FF8C00", "#32CD32", "#6B8E23", "#9F79EE")
names(colStudy) = c("Luecken21a","Oetjen18","Hay18","Krishnan23","Lasry23", "Penter23", "Witkowski20", "Jung22", "Ferrall22") 
seu@misc$colStudy = colStudy

colDisease = c("tan",
               "limegreen","darkgreen","forestgreen",
               "olivedrab2","olivedrab4",
               "mediumpurple3","plum3","orchid3",
               "mediumpurple1","plum1","orchid1",
               "darkorange3","violetred4","indianred4","red","gold",
               "darkorange","violetred3","indianred3",
               "orange","violetred1","indianred1",
               "dodgerblue","royalblue","blue","turquoise2","navy","turquoise4")
colDisease = c("#D2B48C", "#32CD32", "#006400", "#228B22", "#B3EE3A", "#698B22", 
               "#8968CD", "#CD96CD", "#CD69C9", "#AB82FF", "#FFBBFF", "#FF83FA", 
               "#CD6600", "#8B2252", "#8B3A3A", "#FF0000", "#FFD700", 
               "#FF8C00", "#CD3278", "#CD5555", "#FFA500", "#FF3E96", "#FF6A6A", 
               "#1E90FF", "#4169E1", "#0000FF", "#00E5EE", "#000080", "#00868B")
names(colDisease) = c("ctrl",
                      "BALLdn","BALLrl","BALLrm",
                      "orMM","sorMM",
                      "normCMML","mepCMML","monoCMML",
                      "normCMMLx","mepCMMLx","monoCMMLx",
                      "MDS","AML","sAML","tAML","pedAML",
                      "MDSx","AMLx","sAMLx",
                      "MDSxx","AMLxx","sAMLxx",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")


colDisease = c("tan","limegreen","olivedrab","plum",
               "darkorange","violetred","indianred","red","gold",
               "dodgerblue","royalblue","blue","turquoise2","navy","turquoise4")
colDisease = c("#D2B48C", "#32CD32", "#6B8E23", "#DDA0DD", 
  "#FF8C00", "#D02090", "#CD5C5C", "#FF0000", 
  "#FFD700", "#1E90FF", "#4169E1", "#0000FF", 
  "#00E5EE", "#000080", "#00868B")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")
seu@misc$colDisease = colDisease

# More visually pleasing
colDisease = c("#E8D4C0", "#58D858", "#88A040", "#D8A0D8", 
               "#FF8C00",   "#C84090", "#E04040",  "#C85858",
               "#E6C820", "#4090E6", "#5070D8", "#3850C8", 
               "#00B8C8", "#303080", "#206880")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")
seu@misc$colDisease = colDisease


colL2plus = c(
  "#dda0dd","#00ced1","#4682b4","#556b2f","#7b68ee","#9E7C5A","#f0e68c",
  "#d4af37","#87cefa","#FF5733","#D85D7E","#228b22","#9C6FA4","#f4a460",
  "#8b4513","#008080","#808000","#FF7900","#00fa9a","#ba55d3","#48B789",
  "#deb887","#9D4C8F","#F4C542","#E35A5A","#A34F6B","#ffc0cb","#b03060",
  "#dc143c","#800080","#0000ff","#483d8b","#3cb371","#1e90ff","#f4B942",
  "#9acd32","#00ff00","#ffa07a","#7453AB","#AA6D8E","#57A361","#cb16ff",
  "#964B02","#6CB0B7","#5283B1","#7fffd4","#C691D0","#8fbc8f","#EFAF4E")
names(colL2plus) = levels(seu$l2plus_celltype)
  
  
names(colL2plus) = c("HSC"        , "HSC-LMPP"  , "LMPP"        , "CMP"     , "CLP"       , "PreT"      ,"PreProB" ,   
                     "ProBcycling", "ProB"      , "HSC-MEP"     , "MEP"     , "ERP"       , "MKP"       ,"EOBM"    ,   
                     "CDP"        , "GMP"       , "GMPcycling"  , "pre-mDC" , "pre-pDC"   , "ASDC"      ,"pDC"     ,   
                     "cDC1"       , "cDC2"      , "CD14Mono"    , "CD16Mono", "Macrophage", "EarlyEry"  ,"MidEry"  ,   
                     "LateEry"    , "Platelet"  , "Stromal"     , "PreB"    , "TransB"    , "NaiveB"    ,"MemB"    ,   
                     "PlasmaB"    , "CD4Naive"  , "CD4Mem"      , "CD4Treg" , "gdT"       , "MAIT"      ,"CD8Naive",   
                     "GZMK+CD8Eff", "GZMB+CD8Eff", "CD56NK"     ,  "CD16NK" ,  "NKadaptive",  "NKcycling",  "KIT+NK")


seu@misc$colL2plus = colL2plus

colL3 = c(
  "#dda0dd","#4682b4","#556b2f","#7b68ee",
  "#87cefa","#D85D7E","#f4a460",
  "#008080","#00fa9a","#FF7900", "#48B789","#9D4C8F",
  "#F4C542","#E35A5A","#A34F6B","#ffc0cb",
  "#dc143c","#800080","#0000ff","#3cb371","#1e90ff","#9acd32",
  "#00ff00","#ffa07a","#7453AB","#AA6D8E","#57A361","#cb16ff",
  "#964B02","#6CB0B7","#5283B1","#7fffd4","#8fbc8f")
names(colL3) = c("HSC"       , "LMPP"  , "CMP"     , "CLP"       , 
                 "ProB"      , "MEP"   , "EOBM"    ,   
                 "GMP"       , "pre-pDC", "pre-mDC", "pDC"   , "cDC"     , 
                 "CD14Mono"  , "CD16Mono", "Macrophage", "EarlyEry"  ,
                 "Ery"       , "Platelet"  , "Stromal"   , "TransB"    , "B" , "PlasmaB"    ,
                 "CD4Naive"  , "CD4Mem"      , "CD4Treg" , "gdT"       , "MAIT"      ,"CD8Naive",   
                 "GZMK+CD8Eff", "GZMB+CD8Eff", "CD56NK"  , "CD16NK" ,  "NKcycling")

seu@misc$colL3 = colL3

colL3 = c(
  "#dda0dd","#4682b4","#556b2f","#7b68ee",
  "#87cefa","#D85D7E","#f4a460",
  "#008080","#00fa9a","#FF7900", rep("grey",23))
names(colL3) = c("HSC"       , "LMPP"  , "CMP"     , "CLP"       , 
                 "ProB"      , "MEP"   , "EOBM"    ,   
                 "GMP"       , "pre-pDC", "pre-mDC", "pDC"   , "cDC"     , 
                 "CD14Mono"  , "CD16Mono", "Macrophage", "EarlyEry"  ,
                 "Ery"       , "Platelet"  , "Stromal"   , "TransB"    , "B" , "PlasmaB"    ,
                 "CD4Naive"  , "CD4Mem"      , "CD4Treg" , "gdT"       , "MAIT"      ,"CD8Naive",   
                 "GZMK+CD8Eff", "GZMB+CD8Eff", "CD56NK"  , "CD16NK" ,  "NKcycling")

seu@misc$colL3 = colL3

# seu@misc$colStudy = c(brewer.pal(3,"Pastel2"), brewer.pal(4, "Dark2"))
# names(seu@misc$colStudy) = c("Luecken21a","Oetjen18","Hay18","Krishnan23","Lasry23","Penter23", "Witkowski20")



colDisease = c("tan","limegreen","olivedrab2","olivedrab",
               "darkorange","mediumpurple","indianred","red","gold",
               "dodgerblue","royalblue","blue","cyan","navy","turquoise4")

colDisease = c("#D2B48C", "#32CD32", "#B3EE3A", "#6B8E23", 
               "#FF8C00", "#9370DB", "#CD5C5C", "#FF0000", "#FFD700", 
               "#1E90FF", "#4169E1", "#0000FF", "#00FFFF", "#000080", "#00868B")

names(colDisease) = c("ctrl","BALLdn","MM",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")





colStudy = c("#B3E2CD", "#FDCDAC", "#CBD5E8", "royalblue", "violetred", "darkorange","limegreen","olivedrab","mediumpurple2")
names(colStudy) = c("Luecken21a","Oetjen18","Hay18","Krishnan23","Lasry23", "Penter23", "Witkowski20", "Jung22", "Ferrall22") 
seuRef@misc$colStudy = colStudy
colDisease = c("tan","limegreen","olivedrab","plum",
               "darkorange","violetred","indianred","red","gold",
               "dodgerblue","royalblue","blue","turquoise2","navy","turquoise4")
names(colDisease) = c("ctrl","BALLdn","MM","CMML",
                      "MDS","AML","sAML","tAML","pedAML",
                      "aCML","bCML","cmbcCML","clbcCML","mbcCML","lbcCML")
seuRef@misc$colDisease = colDisease


# Sex, Age, Gender
seu$sexAge = tstrsplit(colnames(seu),"-")[[3]]
seu$sex = str_sub(seu$sexAge,1,1)
seu$age = tstrsplit(colnames(seu),"-")[[3]]
seu$age = as.numeric(gsub("M|F|U","", seu$age))
seu$ageBand = cut(seu$age, breaks = c(0:9*10))


tmp = cbind(seuMerge_DN$orig.ident,seuMerge_DN$sex)
tmp = unique(tmp)

seuMerge_DN$age = tstrsplit(colnames(seuMerge_DN),"-")[[3]]
seuMerge_DN$age = gsub("M|F|U","", seuMerge_DN$age)
tmp = seuMerge_DN$age
# remove NA is tmp
tmp = tmp[which(tmp != "NA")]
tmp = as.numeric(tmp)
min(tmp)
