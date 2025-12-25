# Phenotypes
# Objective: Process phenotypic measurements
# Created by: Guillaume Ramstein (ramstein@qgg.au.dk)
# Created on: 7/19/2024

#--------------------------------------------------------
# Script parameters
#--------------------------------------------------------
setwd("C:/Users/au686885/OneDrive - Aarhus Universitet/Projects/SIEVE/Analyses/permutation_tests/data/phenotypes/")

# Graphics
output_file <- "phenotypes.rds"

#-------------------------------------------------
# Functions
#-------------------------------------------------
library(tidyverse)

#-------------------------------------------------
# Data
#-------------------------------------------------
datasets <- list()

#-----------------------------
# Germinations
#-----------------------------

for (generation in c('M3','M4'))
{
  
  raw.germination <- read.table(paste0(generation,'.tsv'),
                                header=TRUE,
                                sep='\t',
                                fill=TRUE,
                                stringsAsFactors=FALSE)
  
  raw.germination <- raw.germination[, c("ID", "germination", "notes")]
  
  germinations <- data.frame()
  
  for (index in 1:nrow(raw.germination))
  {
    
    items <- strsplit(raw.germination$notes[index], split=' ')[[1]]
    albino <- 0
    faulty <- 0
    
    if (length(items) > 0)
    {
      
      faulty <- sum(na.omit(as.integer(items[1:length(items)])))
      value <- NA
      values <- as.integer(items[1:length(items)])
      
      for (index2 in 1:length(items) )
      {
        
        if (!is.na(values[index2])) {
          
          value <- values[index2]
          
        } else {
          
          if (length(grep('albino', items[index2])) > 0) {
            
            albino <- value
            
          }
            
          
        }
          
      }
    
      }
    
    germinations <- rbind(germinations,
                          data.frame('ID'=raw.germination$ID[index],
                                     'germinations'=as.integer(raw.germination$germination[index])-albino,
                                     'faulty'=faulty,
                                     'albino'=albino,
                                     stringsAsFactors=FALSE))
  
  }
  
  germinations <- list(germinations)
  names(germinations) <- paste('germinations', generation, sep='.')
  
  datasets <- c(datasets, germinations)
  
  rm(raw.germination, germinations)
  
}

#-----------------------------
# Weight
#-----------------------------
datasets <- c(datasets,
              list('weight.M3'=read.table('M3.weight.tsv',
                                          header=TRUE,
                                          sep='\t',
                                          fill=TRUE,
                                          stringsAsFactors=FALSE)),
              list('weight.M4'=read.table('M4.weight.tsv',
                                          header=TRUE,
                                          sep='\t',
                                          fill=TRUE,
                                          stringsAsFactors=FALSE))
)

#-----------------------------
# Height
#-----------------------------
# M3
datasets <- c(datasets,
              list('height.M3'=read.table('M3.height.tsv',
                                          header=TRUE,
                                          sep='\t',
                                          fill=TRUE,
                                          stringsAsFactors=FALSE))
)

# M4
heights <- read.table('M4.tsv', header=T, sep='\t',fill=T,stringsAsFactors = F)
heights <- heights[c(which(names(heights)=='ID'), which(names(heights)=='height'))]
heights$height <- as.numeric(heights$height)
heights <- na.omit(heights)
heights <- heights[order(heights$ID),]

datasets <- c(datasets, list('height.M4'=heights))

rm(heights)

#-----------------------------
# Heading
#-----------------------------
for (generation in c('M3','M4'))
{
  
  headings <- read.table(paste(generation,'.tsv',sep = ''), header=T, sep='\t',fill=T,stringsAsFactors = F)
  
  headings <- headings[c(which(names(headings)=='ID'),which(names(headings)=='heading'))]
  headings$heading <- as.numeric(headings$heading)
  headings <- na.omit(headings)
  headings <- headings[order(headings$ID),]
  
  headings <- list(headings)
  names(headings) <- paste('heading', generation, sep='.')
  
  datasets <- c(datasets,headings)
  
}

rm(headings)

#-----------------------------
# Table
#-----------------------------
for (generation in c('M2','M3','M4'))
{
  DF <- data.frame()
  tables <- c('1a','1b','2a','2b','3a','3b','4a','4b')
  
  for (table in tables)
  {
    tmp <- read.table(paste0(generation,'.table.', table, '.tsv'),
                      header=FALSE,
                      sep='\t',
                      fill=TRUE,
                      stringsAsFactors=FALSE)
    
    for (y in 1:nrow(tmp)) {
      for (x in 1:ncol(tmp)) {
        
        DF <- rbind(DF,
                    data.frame('ID'=tmp[y, x],
                               'table'=table,
                               'x'=x,
                               'y'=y,
                               stringsAsFactors=FALSE))
        
      }
        
    }
    
  }
  
  table <- list(DF)
  names(table) <- paste('table', generation, sep='.')
  datasets <- c(datasets, table)
  
}
rm(table)

#-----------------------------
# Output
#-----------------------------
saveRDS(datasets, output_file)
