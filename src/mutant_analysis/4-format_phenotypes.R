# Phenotypes
# Objective: Process phenotypic measurements
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk), Camous Moslemi (camous@clin.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("C:/Users/au686885/OneDrive - Aarhus Universitet/Projects/SIEVE/Analyses/WP0/DATA/phenotypes/")

# Layout
layout_dir <- "layout/"

generations <- c("M3", "M4")
tables <- c("1a","1b","2a","2b","3a","3b","4a","4b")

# Graphics
output_file <- "phenotypes.rds"

#-------------------------------------------------
# Functions
#-------------------------------------------------
library(tidyverse)
library(openxlsx)
library(foreach)

#-------------------------------------------------
# Data
#-------------------------------------------------
datasets <- list()

#-----------------------------
# Germinations
#-----------------------------
for (generation in generations) {
  
  raw <- read.table(paste0(generation,"_germination_heading.tsv"),
                                header=TRUE,
                                sep="\t",
                                fill=TRUE,
                                stringsAsFactors=FALSE) %>%
    dplyr::select(ID, germination, notes)
  
  DF <- foreach(index=1:nrow(raw), .combine=rbind) %do% {
    
    items <- strsplit(raw$notes[index], split=" ")[[1]]
    albino <- 0
    faulty <- 0
    
    if (length(items) > 0) {
      
      faulty <- sum(na.omit(as.integer(items[1:length(items)])))
      value <- NA
      values <- as.integer(items[1:length(items)])
      
      for (index2 in 1:length(items) ) {
        
        if (!is.na(values[index2])) {
          
          value <- values[index2]
          
        } else {
          
          if (length(grep("albino", items[index2])) > 0) {
            
            albino <- value
            
          }
          
        }
        
      }
      
    }
    
    data.frame("ID"=raw$ID[index],
               "germinations"=as.integer(raw$germination[index]),
               "faulty"=faulty,
               "albino"=albino,
               stringsAsFactors=FALSE)
    
  }
  
  datasets[[paste("germinations", generation, sep=".")]] <- DF
  
}

#-----------------------------
# Heading
#-----------------------------
for (generation in generations) {
  
  DF <- read.table(paste0(generation,"_germination_heading.tsv"),
                         header=TRUE,
                         sep="\t",
                         fill=TRUE,
                         stringsAsFactors=FALSE) %>%
    dplyr::select(ID, heading) %>%
    na.omit()
  
  datasets[[paste("heading", generation, sep=".")]] <- DF
  
}

#-----------------------------
# Plant height and total seed weight
#-----------------------------
for (trait in c("height", "weight")) {
  
  for (generation in generations) {
    
    DF <- read.csv(paste0(generation, "_", trait, ".csv"),
                   header=TRUE,
                   stringsAsFactors=FALSE) %>%
      na.omit()
    
    DF <- DF[DF[, trait] > 0, ]
    
    datasets[[paste(trait, generation, sep=".")]] <- DF
    
  }
  
}

#-----------------------------
# Table layout
#-----------------------------
for (generation in generations) {
  
  DF <- data.frame()
  
  for (table in tables) {
    
    tmp <- read.table(paste0(layout_dir, generation,".table.", table, ".tsv"),
                      header=FALSE,
                      sep="\t",
                      fill=TRUE,
                      stringsAsFactors=FALSE)
    
    for (y in 1:nrow(tmp)) {
      for (x in 1:ncol(tmp)) {
        
        DF <- rbind(DF,
                    data.frame("ID"=tmp[y, x],
                               "table"=table,
                               "x"=x,
                               "y"=y,
                               stringsAsFactors=FALSE))
        
      }
        
    }
    
  }
  
  datasets[[paste("table", generation, sep=".")]] <- DF
  
}

#-----------------------------
# Output
#-----------------------------
saveRDS(datasets, output_file)

write.xlsx(datasets, sub("rds$", "xlsx", output_file))
