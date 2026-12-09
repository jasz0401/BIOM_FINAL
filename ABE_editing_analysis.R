# plot_editing.R

#created 12-09-2026

#@author: Jasmine (Jingtian) Zhang

#Goal: compare the percent of reads at fixed positions of the psck9 target ebtween ABEmax treated and untreated samples. 

#Data: public amplicon sequencing data from Rothgangl et al. 2021 (GEO GSE168365; SRA runs SRR13865446-449 treated, SRR13865456 untreated). This pipeline is newly written specifically for analyzing this data set. 

#Output: a table of percent editing at each popsition (editing_percent.csv) and a heatmap of those percentages (editing_heatmap.png)

library(tidyverse)

# Configuration

# create a look up table to pair reference sequence position to the editable adnine position in the guide.
position_labels <- tibble (
    position = c(79, 77, 70, 67, 66),
    guide_position = c("A4","A6", "A13", "A16", "A17")
)

#provide a list to map each sample's SRA number to the actual label
sample_labels <- tibble(
    sample = c("SRR13865446", "SRR13865447", "SRR13865448", "SRR13865449", "SRR13865456"),
    label = c("Rep 1", "Rep 2", "Rep 3", "Rep 4", "Untreated" )
)

#read the counts

#create a new variable to load the edited and unedited read counts for each sample at each target position
counts <- read_tsv("edit_counts.tsv")

# calculated percent edited 

#load the previous "count" table and save the edits in a new variable called "editing"
editing <- counts %>% 
    left_join(position_labels, by = "position") %>% #add guide label(ie. A4) fpr each position
    left_join(sample_labels, by = "sample") %>% #add label to each SRA ID
    mutate(percent_edited = 100 * edited/ (edited + matched),#calcualte and add editing percentage for each sample
        guide_position = factor(guide_position, levels = position_labels$guide_position)) #tell the code which label to use on the plot - in this case, guide position will be used for the final plot

write_csv(editing, "editing_percent.csv") #save the final result in a table called "editing_percent.csv". 

#generate the heatmap

ggplot(editing, aes(x= guide_position, y = label, fill = percent_edited)) + geom_tile(color = "white")+ geom_text(aes(label = round(percent_edited,1))) + scale_fill_gradient(low = "white", high = "steelblue", limits = c(0,100))+ labs(title = "A-G editing at the Pcsk9 target", x = "Adenine position in the guide (5'- 3')", y = NULL, fill = "% editing") + theme_minimal()

ggsave("editing_heatmap.png")
