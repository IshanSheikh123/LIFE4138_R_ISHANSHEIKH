#rm(list = ls())
#install.packages(c("ggrepel", "pheatmap"))
#install.packages("tidyverse")
#if
    #install.packages("tidyverse") = FALSE
#install.packages("tidyverse")
#if
    #install.packages("tidyverse") == FALSE
#install.packages("tidyverse")
#if
    #install.packages("tidyverse") == FALSE)
#{install.packages("tidyverse")
#}
#if (require("tidyverse"))
 #   install.packages("tidyverse")
#if (!require("tidyverse")) 
   # install.packages("tidyverse") # data science analysis package
#if (!require("dplyr")) 
    #install.packages("dplyr") # makes wide info to long format
#if (!require("ggplot2")) 
    #install.packages("ggplot2") # helps make plots of various kinds
# these will only install the packages if its not already present in your pc
# i re-read and saw these are not needed.
library(tidyverse)
library(dplyr)
library(ggplot2)
# libraries require activation before use in code.
read_dseq2_data <- function(filename) {
    #df1 <- read.csv(filename) # input the first csv. NEVERMIND IT'S A TSV FILE NOT CSV!
    #df1 <- read.tsv(filename) 
    #df2 <- read_tsv(filename)
    if (!file.exists(filename)) {
        stop(paste("file not found:", filename))
    } # added in later for error handling. learnt from stackoverflow and google
    #df$baseMean <- as.numeric(df$baseMean) more error handling will convert any odd entries into numeric values so functions can work
    #df$log2FoldChange <- as.numeric(df$log2FoldChange) won't work here as file not even read yet
    df <- read_tsv(filename) 
    dseq2_columns <- c(
    "gene_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "pvalue",
    "padj"
    ) # adding columns listed in the csv file.
    missing <- setdiff(dseq2_columns, colnames(df))
    if (length(missing) > 0) {
        stop(paste("Missing required columns:",
                   paste(missing, collapse = ", ")))
   # df$baseMean <- as.numeric(df$baseMean)
   # df$log2FoldChange <- as.numeric(df$log2FoldChange)
    }
    df$baseMean <- as.numeric(df$baseMean)
    df$log2FoldChange <- as.numeric(df$log2FoldChange) # as.numeric adapted from translation r script and google.
    df$lfcSE <- as.numeric(df$lfcSE)
    df$pvalue <- as.numeric(df$pvalue)
    #df$padj <- as.numeric9df$padj)
    df$padj <- as.numeric(df$padj)
    return(df)#return df of first csv
        }
#if (length(missing) > 0) {
    #s#top(
     # paste(
      #  "Missing required columns:",
      #  paste(missing, collapse = ", ") example for error handling in r script 
#read_dseq2_data2 <- function(filename) {
    #df2 <- read.csv(filename) # input the second csv. NEVERMIND IT'S A TSV FILE NOT CSV!
    #df2 <- read.tsv(filename) wrong command
   # df2 <- read_tsv(filename)
    #dseq2_columns_2 <- c(
    #"gene_id",
    #"baseMean",
   # "log2FoldChange",
   # "lfcSE",
   # "pvalue",
  #  "padj"
   # ) 
  # return(df2)#gives a dataframe of the data contained in second csv.
       # }
# I realised I can just call the first function twice rather than make a whole new one.
#Dataset1 <- read_dseq2_data(A_vs_B.deseq2.results(1).tsv)
#Dataset2 <- read_dseq2_data(A_vs_C.deseq2.results(1).tsv) needed quotations around filename 
#Dataset1 <- read_dseq2_data("A_vs_B.deseq2.results(1).tsv")
#Dataset2 <- read_dseq2_data("A_vs_C.deseq2.results(1).tsv")
Dataset1 <- read_dseq2_data("A_vs_B.deseq2.results.tsv")
Dataset2 <- read_dseq2_data("A_vs_C.deseq2.results.tsv")
#head(Dataset1)
#head(Dataset2) just checking everything working here.

# now want to look for errors and clean them like the r script from q11
#clean_data <- function(df) {
  
 # df <- df %>%
   # filter(treatment %in% TREATMENTS)
  
 # df <- df %>%
    #filter(treatment !="High") # we would be losing many of our results. we need to compare all 3 of low medium and high.
  
#  df <- df %>%
  #  filter(day %in% MEASUREMENT_DAYS)
  
  #df <- df %>%
 #   filter(!is.na(mass_mg))
  
  #df <- df %>%
   # filter(mass_mg > 0)
  
#  df <- df %>%
   # arrange(treatment, individual, day)
  
#  return(df)
#}
# this is just here for an example for me to work with it

clean_data <- function(df) {
    df <- df %>%
#   filter(!is.na(mass_mg))
    filter(!is.na(padj))

    df <- df %>%
    filter(!is.na(log2FoldChange))

    df <- df %>%
    filter(!is.na(gene_id))

    df <- df %>%
    filter(!is.na(baseMean))

    df <- df %>%
    filter(!is.na(pvalue))
        
    df <- df %>%
    filter(!is.na(lfcSE)) # this column is actually probably not needed as if there is no log2foldchange it won't appear anyway
    # for duplication removal I found this on stackoverflow: df[!duplicated(df), ]

   # df <- df[!duplicated(df(gene_id), ]
    df <- df[!duplicated(df$gene_id), ]

    return(df)
}

Dataset1 <- clean_data(Dataset1)
Dataset2 <- clean_data(Dataset2)
#nrow(Dataset1) from workshops. checks if the clean data function worked as it will be different number of rows before and after
#nrow(Dataset2)


up_down_regulatedgenes <- function(df) {  #used genomics deseq2 practical to help learn how to do this 
    df$regulatedupordown <- "gene is of no significance" # need to create new column 
   # ifelse
    #df$padj < 0.05 
    # significant if padj < 0.05 and log2foldchange > 0. = upregulated
    # learnt how to combine ifelse conditions on stackoverflow
    df$regulatedupordown <- ifelse(df$padj < 0.05 & df$log2FoldChange > 1, "up", df$regulatedupordown) 
    #df$regulatedupordown <- ifelse(df$padj > 0.05 & df$log2FoldChange < 1, "down", df$regulatedupordown) actually downregulated genes need padj <0.05 too just log2fold the other way
    df$regulatedupordown <- ifelse(df$padj < 0.05 & df$log2FoldChange < -1, "down", df$regulatedupordown)
    return(df)
}


Dataset1 <- up_down_regulatedgenes(Dataset1)
Dataset2 <- up_down_regulatedgenes(Dataset2)
#head(Dataset1$regulatedupordown) checking it exists after running function
#learnt summary tool from practical
#summary(padj)
summary(Dataset1$padj)
#summary(Dataset1$Log2FoldChange)
summary(Dataset1$log2FoldChange)
summary(Dataset1$pvalue)

summary(Dataset2$padj)
summary(Dataset2$log2FoldChange)
summary(Dataset2$pvalue)
# forgot to add tables
table(Dataset1$regulatedupordown)
table(Dataset2$regulatedupordown)

volcanoplot1 <- function(df) { # learnt volcano plot in deseq2 practical
    Volcano_plot1 <- ggplot(data = df, # i already cleaned the data so can just use df 
       #aes(x = log2FoldChange, y = -log10(padj), colour = DiffExpressed, label = DElabel)) + # DElabel not working as I haven't labelled, I don't need gene labels yet
        aes(x = log2FoldChange, y = -log10(padj), colour = regulatedupordown)) + # the colour code will be based on up down regulation from what we made earlier.
  geom_point(alpha = 0.7) +
  theme_classic() +
 # geom_text_repel(size = 3, max.overlaps = 10, show.legend = FALSE) + this not needed and not working due to no labels
  scale_colour_manual(values = c("blue", "black", "red")) +
  labs(title = "A vs B",
       x = "Log2 Fold Change", y = "-Log10 Adjusted p-value", colour = "Expression") +
  theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5),
    #panel.border = element_rect(color = "black", fill = NA, size = 0.8)) “The `size` argument of `element_rect()` is deprecated as of ggplot2 3.4.0. Please use the `linewidth` argument instead.”
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))
    print(Volcano_plot1)
    #ggsave(VolcanoPlot)
   # ggsave(Volcanoplot.png)
    ggsave("Volcanoplot1.png")
}

#Dataset1 <- volcanoplot(Dataset1) actually that will save over.
volcanoplot1(Dataset1)
#volcanoplot(Dataset1)
#volcanoplot(Dataset2)
# this overwrites Dataset1 with Dataset2 so the png only shows 1 plot.
# can make a seperate function for the 2nd plot


volcanoplot2 <- function(df) { # learnt volcano plot in deseq2 practical
    Volcano_plot2 <- ggplot(data = df, # i already cleaned the data so can just use df 
       #aes(x = log2FoldChange, y = -log10(padj), colour = DiffExpressed, label = DElabel)) + # DElabel not working as I haven't labelled, I don't need gene labels yet
        aes(x = log2FoldChange, y = -log10(padj), colour = regulatedupordown)) + # the colour code will be based on up down regulation from what we made earlier.
  geom_point(alpha = 0.7) +
  theme_classic() +   # log10 used as it lets us plot points closer otherwise the points would be drastically different and incomparable.
 # geom_text_repel(size = 3, max.overlaps = 10, show.legend = FALSE) + this not needed and not working due to no labels
  scale_color_manual(values = c("blue", "black", "red")) +
  labs(title = "A vs C",
       x = "Log2 Fold Change", y = "-Log10 Adjusted p-value", colour = "Expression") +
  theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))
    print(Volcano_plot2)
    #ggsave(VolcanoPlot)
   # ggsave(Volcanoplot.png)
    ggsave("Volcanoplot2.png")
}
volcanoplot2(Dataset2)
# need to add titles probably so can differentiate the 2 plots in the png


MAplot1 <- function(df) {  # learnt this from youtube
    #ggplot(data = df, aes(x = log2FoldChange, y = log10(padj), colour)+ axis wrong way round for ma plot
        #ggplot(data = df, aes(x = -log10(padj), y =log2FoldChange , colour)+
        #ggplot(data = df, aes(x = baseMean, y =log2FoldChange , colour=up_down_regulatedgenes)+ # called function name on accident
        #ggplot(data = df, aes(x = baseMean, y =log2FoldChange , colour=regulatedupordown)+
        #ggplot(data = df, aes(x = -Log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ # needed log10 as basemean points were too far apart when ran
        #ggplot(data = df, aes(x = Log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ # when i did -log10 it looked strange so went back and fixed after google searching what to use for when.
        MAplot1 <- ggplot(data = df, aes(x = log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ #log lower case
        geom_point(alpha = 0.7, size = 1.2)+ 
   # scale_color_manual(values = c("blue", "black", "red")) + the video altered slightly the volcano plot
        scale_color_manual(values = c("down" = "blue",
                              "gene is of no significance" = "grey",
                              "up" = "red"))+
     labs(title = "A vs B",
       #x = "-log10baseMean", y = "Log2 Fold Change", colour = "Expression") +
          x = "log10(baseMean)", y = "Log2 Fold Change", colour = "Expression") +
        theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))    
    print(MAplot1)
    ggsave("MAplot1.png")
}
MAplot1(Dataset1)

MAplot2 <- function(df) {  # learnt this from youtube and mixed with volcano info
    #ggplot(data = df, aes(x = log2FoldChange, y = log10(padj), colour)+ axis wrong way round for ma plot
        #ggplot(data = df, aes(x = -log10(padj), y =log2FoldChange , colour)+
        #ggplot(data = df, aes(x = baseMean, y =log2FoldChange , colour=up_down_regulatedgenes)+ # called function name on accident
        #ggplot(data = df, aes(x = baseMean, y =log2FoldChange , colour=regulatedupordown)+
        #ggplot(data = df, aes(x = -Log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ # needed log10 as basemean points were too far apart when ran
        #ggplot(data = df, aes(x = Log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ # when i did -log10 it looked strange so went back and fixed after google searching what to use for when.
        MAplot2 <- ggplot(data = df, aes(x = log10(baseMean), y =log2FoldChange , colour=regulatedupordown))+ #log lower case
        geom_point(alpha = 0.7, size = 1.2)+ 
   # scale_color_manual(values = c("blue", "black", "red")) + the video altered slightly the volcano plot
        scale_color_manual(values = c("down" = "blue",
                              "gene is of no significance" = "grey",
                              "up" = "red"))+
     labs(title = "A vs C",
       #x = "-log10baseMean", y = "Log2 Fold Change", colour = "Expression") +
          x = "log10(baseMean)", y = "Log2 Fold Change", colour = "Expression") +
        theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))    
    print(MAplot2)
    ggsave("MAplot2.png")
}
MAplot2(Dataset2)

#ggplot(aes(x = mass), data = starwars)+ ggplot from workshop
  #geom_histogram()


histogram1 <- function(df) {
    #histogram1 <- ggplot(aes(x = "padj"
    #histogram1 <- ggplot(aes(x = "pvalue"), data = df)
    histogram1 <- ggplot(aes(x = pvalue), data = df)+
    geom_histogram()
    print(histogram1)
    ggsave("histogram1.png")
}
histogram1(Dataset1)

histogram2 <- function(df) {
    #histogram1 <- ggplot(aes(x = "padj"
    #histogram1 <- ggplot(aes(x = "pvalue"), data = df)
    histogram2 <- ggplot(aes(x = pvalue), data = df)+
    geom_histogram()
    print(histogram2)
    ggsave("histogram2.png")
}
histogram2(Dataset2)


# looked at google and other resources on heatmap information.
# so I need to get the most siginicant genes from each data set, filter out dupes, combine then compare and make thee plot 
# geom_tiles to make heatmap i found example on stackoverflow and watched youtube
 # tile with black contour
  #geom_tile(color="black") + 
  # B&W theme, no grey background
  #theme_bw() + 
  # square tiles
# starwars %>%
#select(name, height)%>%
#arrange(desc(height)) %>% example of how to get get top of list
   
  #head() 
   # head(1)

#Dataset1Top <- Dataset1 %>% select(padj) %>% head(10)
Dataset1Top <- Dataset1 %>% arrange(padj) %>% head(10) 
Dataset2Top <- Dataset2 %>% arrange(padj) %>% head(10) 

#head(Dataset1Top)
#head(Dataset2Top) just checking it worked
#nrow(Dataset1Top) made sure it only gave 10 
#Heatmap <- function(df){
TopDExpressedGenes <- c(Dataset1Top$gene_id, Dataset2Top$gene_id) #making one dataset of just all the most significantly expressed diffrential genes
#topDExpressedGenes <- unique(topDExpressedGenes)
TopDExpressedGenes <- unique(TopDExpressedGenes) # getting rid of duplicates
Dataset1$comparison <- "A vs B"
Dataset2$comparison <- "A vs C"
#"A vs B vs C" <- rbind(Dataset1, Dataset2)
MixedData <- rbind(Dataset1, Dataset2)
#HeatMapData <- MixedData %>% filter gene_id %>% topDExpressedGenes
#HeatMapData <- MixedData %>% filter(gene_id) %>% topDExpressedGenes
#HeatMapData <- MixedData %>% filter (gene_id %in% topDExpressedGenes) # in command from insect checks if that gene_id is in topdexpressedgenes
HeatMapData <- MixedData %>% filter (gene_id %in% TopDExpressedGenes)
heatmap_plot <- ggplot(HeatMapData, aes(x = comparison, y = gene_id, fill = log2FoldChange)) +
      geom_tile(color = "black") +
      scale_fill_gradient2(low = "blue", mid = "white", high = "red") + #tried a bunch of different colours but these looked the best and matched the other plots
      labs(title = "",
           x = "Comparison", y = "Gene", fill = "Log2 FC") +
      theme_bw() 
 
print(heatmap_plot)
#gsave("heatmap.png")
ggsave("heatmap.png")
#}
# does not need to be function actually

#deseq2 practical learnt collection of up+down regulated genes via use of subset

#Significant_gene_list <- function(df):
Significant_gene_list1 <- function(df) {
     #UpregulatedGenes   <- subset(df, regulatedupordown = "up")
   # DownregulatedGenes <- subset(df, regulatedupordown = "down")
     #UpgulatedGenes   <- subset(df, regulatedupordown == "up")
    UpregulatedGenes1 <- subset(df, regulatedupordown == "up")
    #DownregulateGenes <- subset(df, regulatedupordown == "down")
    DownregulatedGenes1 <- subset(df, regulatedupordown == "down")
    #UpregulatedGene1s   <- UpregulatedGenes1 %>% arrange(padj)
    UpregulatedGenes1   <- UpregulatedGenes1 %>% arrange(padj)
    #DownregulatedGenes <- DownRegulatedGenes %>% arrange(padj)
    DownregulatedGenes1 <- DownregulatedGenes1 %>% arrange(padj)
    UpregulatedGenes1   <- UpregulatedGenes1 %>% select(gene_id, log2FoldChange, pvalue, padj)
    DownregulatedGenes1 <- DownregulatedGenes1 %>% select(gene_id, log2FoldChange, pvalue, padj)
    write.csv(UpregulatedGenes1,   "A_vs_B_Upgenes.csv",   row.names = FALSE)
    write.csv(DownregulatedGenes1, "A_vs_B_Downgenes.csv", row.names = FALSE)
}
Significant_gene_list1(Dataset1) # added 1 like the rest as I realised I needed 2 functions again

Significant_gene_list2 <- function(df) {
     #UpregulatedGenes   <- subset(df, regulatedupordown = "up")
   # DownregulatedGenes <- subset(df, regulatedupordown = "down")
     #UpgulatedGenes   <- subset(df, regulatedupordown == "up")
    UpregulatedGenes2 <- subset(df, regulatedupordown == "up")
    #DownregulateGenes <- subset(df, regulatedupordown == "down")
    DownregulatedGenes2 <- subset(df, regulatedupordown == "down")
    #UpregulatedGene1s   <- UpregulatedGenes1 %>% arrange(padj)
    UpregulatedGenes2   <- UpregulatedGenes2 %>% arrange(padj)
    #DownregulatedGenes <- DownRegulatedGenes %>% arrange(padj)
    DownregulatedGenes2 <- DownregulatedGenes2 %>% arrange(padj)
    UpregulatedGenes2   <- UpregulatedGenes2 %>% select(gene_id, log2FoldChange, pvalue, padj)
    DownregulatedGenes2 <- DownregulatedGenes2 %>% select(gene_id, log2FoldChange, pvalue, padj)
    #write.csv(UpregulatedGenes2,   "A_vs_B_up_genes(2).csv",   row.names = FALSE) I realised it should be A vs C 
    #write.csv(DownregulatedGenes2, "A_vs_B_down_genes(2).csv", row.names = FALSE)
    write.csv(UpregulatedGenes2,   "A_vs_C_UpGenes.csv",   row.names = FALSE)
    write.csv(DownregulatedGenes2, "A_vs_C_DownGenes.csv", row.names = FALSE)
}
Significant_gene_list2(Dataset2)

# additional analysis will be through use of density plot
# learned density plot during deseq2 practical 
#density_plot <- function(df) {
density_plot <- ggplot(MixedData, aes(x = log2FoldChange, fill = comparison)) +
  geom_density(alpha = 0.5) +
  labs(title = "", 
       x = "Log2 Fold Change", y = "Density", fill = "Comparison") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5)) # the plot was very difficult to read as the points were very spread out

print(density_plot)
ggsave("DensityPlotOflog2FoldChange.png")
   # }
# like the heatmap because both use same mixed data function not needed here.


