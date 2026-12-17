## ---------------------------
##
## Script name: Rayyan_data_prep
##
## Purpose of script:
##   Prepare data for upload to Rayyan
##   Data was extracted from Web of Science and SCOPUS through the online GUI,
##   resulting in multiple .bib files
##     - hits that do not comply with project specifications need to be filtered
##       out. (For example, only scientific articles will be considered)
##     - multiple searches, with different terms were executed, these should
##       checked for doubles (and deduplicated)
##
## Notes:
##   * A low number of doubles were detected by Rayyan later on, so this script
##     does not catch all of them
##
## ---------------------------

library(RefManageR)
library(dplyr)
library(stringi)

##################################
#### FUNCTION TO HANDLE UTF-8 ####
##################################

utf_to_ascii <- function(input_file, output_file){
  bib_lines <- readLines(input_file, encoding = "UTF-8")
  bib_clean <- stri_trans_general(bib_lines, "Latin-ASCII")
  writeLines(bib_clean, output_file, useBytes = TRUE)
}


###########################################
#### SCOPUS hunting bag OR harvest bag ####
###########################################

# Carter1988113 had a "{" in the abstract, causing an error
# this "{" was removed by hand in the raw data file
utf_to_ascii("01_data/01_raw/SCOPUS_250929_huntingbag_OR_harvestbag.bib",
             "01_data/02_clean/SCOPUS_250929_huntingbag_OR_harvestbag.bib")

scopus_1 <- ReadBib("01_data/02_clean/SCOPUS_250929_huntingbag_OR_harvestbag.bib", check = FALSE)

# remove entries without journal info
has_journal <- vector()
for (i in 1:length(scopus_1)){
  if(!(is.null(scopus_1[[i]]$journal))){
    has_journal <- c(has_journal, i)
  }
}

scopus_1_journal <- scopus_1[[has_journal]]

# remove entries without author info
has_author <- vector()
for (i in 1:length(scopus_1_journal)){
  if(!(is.null(scopus_1_journal[[i]]$author))){
    has_author <- c(has_author, i)
  }
}

scopus_1_author <- scopus_1_journal[[has_author]]


# RefManageR cannot handle bibtype "Conference" when it does not have a field called booktitle
# SCOPUS names this field journal
# This SCOPUS file only contains entries that either have bibtype "Article" or "Conference"
# All will be set to "Article" to get rid of issues
# Field type will still contain needed info on whether something is a conference paper or not

scopus_1_author$bibtype <- "Article"


# only keep English entries
scopus_1_english <- scopus_1_author[scopus_1_author$language == "English"]

# remove scopus url
scopus_1_english$url <- NULL


# filter entry types
unique(scopus_1_english$type)
# keep: Article, Short Survey, Review, Conference paper, Editorial, Note
# remove: Erratum, Book chapter

has_correct_type <- vector()
for (i in 1:length(scopus_1_english)){
  if(scopus_1_english[[i]]$type %in% c("Article", "Short survey", "Review", "Conference paper", "Editorial", "Note")){
    has_correct_type <- c(has_correct_type, i)
  }
}

scopus_1_final <- scopus_1_english[[has_correct_type]]



#############################################
#### SCOPUS harvest AND hunting AND data ####
#############################################

utf_to_ascii("01_data/01_raw/SCOPUS_250929_harvest_AND_hunting_AND_data.bib",
             "01_data/02_clean/SCOPUS_250929_harvest_AND_hunting_AND_data.bib")

scopus_2 <- ReadBib("01_data/02_clean/SCOPUS_250929_harvest_AND_hunting_AND_data.bib", check = FALSE)

# remove entries without journal info
has_journal <- vector()
for (i in 1:length(scopus_2)){
  if(!(is.null(scopus_2[[i]]$journal))){
    has_journal <- c(has_journal, i)
  }
}

scopus_2_journal <- scopus_2[[has_journal]]

# remove entries without author info
has_author <- vector()
for (i in 1:length(scopus_2_journal)){
  if(!(is.null(scopus_2_journal[[i]]$author))){
    has_author <- c(has_author, i)
  }
}

scopus_2_author <- scopus_2_journal[[has_author]]

# RefManageR cannot handle bibtype "Conference" when it does not have a field called booktitle
# SCOPUS names this field journal
# This SCOPUS file only contains entries that either have bibtype "Article" or "Conference"
# All will be set to "Article" to get rid of issues
# Field type will still contain needed info on whether something is a conference paper or not

scopus_2_author$bibtype <- "Article"


# only keep English entries
scopus_2_english <- scopus_2_author[scopus_2_author$language == "English"]

# remove scopus url
scopus_2_english$url <- NULL


# filter entry types
unique(scopus_2_english$type)
# keep: Article, Note, Conference paper, Review, Report
# remove: Erratum, Book chapter, Letter


has_correct_type <- vector()
for (i in 1:length(scopus_2_english)){
  if(scopus_2_english[[i]]$type %in% c("Article", "Note", "Conference paper", "Review", "Report")){
    has_correct_type <- c(has_correct_type, i)
  }
}

scopus_2_final <- scopus_2_english[[has_correct_type]]



###################################################
#### Web of Science hunting bag OR harvest bag ####
###################################################

utf_to_ascii("01_data/01_raw/WoS_250929_huntingbag_OR_harvestbag_part1.bib",
             "01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part1.bib")

utf_to_ascii("01_data/01_raw/WoS_250929_huntingbag_OR_harvestbag_part2.bib",
             "01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part2.bib")

utf_to_ascii("01_data/01_raw/WoS_250929_huntingbag_OR_harvestbag_part3.bib",
             "01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part3.bib")

# had to be exported per 1000 entries -> 3 files
wos_1_1 <- ReadBib("01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part1.bib", check = FALSE)
wos_1_2 <- ReadBib("01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part2.bib", check = FALSE)
wos_1_3 <- ReadBib("01_data/02_clean/WoS_250929_huntingbag_OR_harvestbag_part3.bib", check = FALSE)

wos_1 <- wos_1_1 + wos_1_2 + wos_1_3; rm(wos_1_1, wos_1_2, wos_1_3)


# remove entries without journal info
has_journal <- vector()
for (i in 1:length(wos_1)){
  if(!(is.null(wos_1[[i]]$journal))){
    has_journal <- c(has_journal, i)
  }
}

wos_1_journal <- wos_1[[has_journal]]

# remove entries without author info
has_author <- vector()
for (i in 1:length(wos_1_journal)){
  if(!(is.null(wos_1_journal[[i]]$author))){
    has_author <- c(has_author, i)
  }
}

wos_1_author <- wos_1_journal[[has_author]]


# look into bibtype
unique(wos_1_author$bibtype)
# only Article


# only keep English entries
wos_1_english <- wos_1_author[wos_1_author$language == "English"]


# filter entry types
unique(wos_1_english$type)
# keep: c("Article", "Article; Early Access", "Review", "Article; Proceedings Paper", "Note", "Editorial Material", "Article; Data Paper")
# remove: News Item, Correction, Letter


has_correct_type <- vector()
for (i in 1:length(wos_1_english)){
  if(wos_1_english[[i]]$type %in% c("Article", "Article; Early Access", "Review", "Article; Proceedings Paper", "Note", "Editorial Material", "Article; Data Paper")){
    has_correct_type <- c(has_correct_type, i)
  }
}

wos_1_final <- wos_1_english[[has_correct_type]]



#####################################################
#### Web of Science harvest AND hunting AND data ####
#####################################################

utf_to_ascii("01_data/01_raw/WoS_250929_harvest_AND_hunting_AND_data.bib",
             "01_data/02_clean/WoS_250929_harvest_AND_hunting_AND_data.bib")

wos_2 <- ReadBib("01_data/02_clean/WoS_250929_harvest_AND_hunting_AND_data.bib", check = FALSE)

# remove entries without journal info
has_journal <- vector()
for (i in 1:length(wos_2)){
  if(!(is.null(wos_2[[i]]$journal))){
    has_journal <- c(has_journal, i)
  }
}

wos_2_journal <- wos_2[[has_journal]]

# remove entries without author info
has_author <- vector()
for (i in 1:length(wos_2_journal)){
  if(!(is.null(wos_2_journal[[i]]$author))){
    has_author <- c(has_author, i)
  }
}

wos_2_author <- wos_2_journal[[has_author]]


# look into bibtype
unique(wos_2_author$bibtype)
# only Article


# only keep English entries
wos_2_english <- wos_2_author[wos_2_author$language == "English"]


# filter entry types
unique(wos_2_english$type)
# keep: c("Article", "Article; Proceedings Paper", "Article; Early Access", "Review", "Note", "Editorial Material")
# remove: Correction


has_correct_type <- vector()
for (i in 1:length(wos_2_english)){
  if(wos_2_english[[i]]$type %in% c("Article", "Article; Proceedings Paper", "Article; Early Access", "Review", "Note", "Editorial Material")){
    has_correct_type <- c(has_correct_type, i)
  }
}

wos_2_final <- wos_2_english[[has_correct_type]]



###################################
#### CONCAT AND REMOVE DOUBLES ####
###################################

wos_all <- wos_1_final + wos_2_final # merging removed 72 duplicates

scopus_all <- scopus_1_final + scopus_2_final # merging removed 73 duplicates

all_entries <- wos_all + scopus_all


# create dataframe to find doubles
df <- data.frame(key = character(), doi = character(), title = character(), year = character())
for(i in 1:length(all_entries)){
  newrow <- data.frame(key = all_entries[[i]]$key, 
                       doi = coalesce(all_entries[[i]]$doi, NA), 
                       title = all_entries[[i]]$title,
                       year = all_entries[[i]]$year)
  df <- rbind(df, newrow)
}


# slightly adjusting the title and doi to make it more likely to detect doubles
# small gaps become spaces instead
# only letters and spaces are kept (to make sure white-tailed is seen as equal to whitetailed)
df <- df %>% 
  mutate(doi_clean = tolower(doi),
         title_clean = tolower(gsub("[^A-Za-z0-9 ]", "", gsub("\\s+", " ", title)))) %>%
  group_by(doi_clean) %>%
  mutate(seq_num = ifelse(is.na(doi), 1, row_number()))
  

df_unique_doi <- df %>% filter(seq_num == 1) %>%
  ungroup() %>%
  group_by(title_clean, year) %>%
  mutate(seq_num_title = row_number())

df_deduplicated <- df_unique_doi %>% filter(seq_num_title == 1)


all_entries_final <- all_entries[[all_entries$key %in% df_deduplicated$key]]



################
#### EXPORT ####
################

random_str <- sample(1:length(all_entries_final))

import_to_Rayyan_250929 <- all_entries_final[[random_str]]

WriteBib(import_to_Rayyan_250929, "01_data/02_clean/import_to_Rayyan_250929.bib")
