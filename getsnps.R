getsnps <- function(snplist,pop_codes = c('LWK','YRI')){
        # web scraping function to get some SNP info from ncbi and ensembl
        # for ease, get chromosome, bp, gene and consequence from NCBI
        # however, sometimes NCBI lists multiple gene options for a SNP and so these may need double checking for if the function has grabbed the right one
        # get alleles and LWK pop data from ensembl rest api population page
        # note that the ensembl page will actually contain all the info we want except for gene
        # return a dataframe with all the info for the provided snps
        # definitely one of the first functions I wrote, so likely has much room for improvement
  
        cat('Odds of errors increase with runtime. Consider running with snp lists of max 30 at a time.\n')
        # warning marker for missing data
        some_data_not_in_1000genomes <- 0
        x_detected <- 0
        
        packages <- c('rvest','stringr','httr','jsonlite','xml2')
        # library needs character.only when the supplied packages are in string form
        lapply(packages,library, character.only = TRUE)
        outputframe <- data.frame(matrix(ncol = 7+length(pop_codes),nrow = 0))
        ncbiurl_base1 <- 'https://www.ncbi.nlm.nih.gov/snp/'
        ncbiurl_base2 <- '?horizontal_tab=true'
        ensemblurl_base1 <- 'https://rest.ensembl.org/variation/human/'
        ensemblurl_base2 <- '?pops=1'
        x_adjust_base2 <- '?population_genotypes=1'
        
        i <- 0
        for (snp in snplist){
                # establish basic info, like report to user and the urls for sites to search
                i <- i+1
                cat(paste('\nWorking on SNP ', i, ': ', snp, sep = ''))
                newrow <- c(snp)
                ncbiurl <- paste(ncbiurl_base1,snp,ncbiurl_base2,sep='')
                ensemblurl <- paste(ensemblurl_base1,snp,ensemblurl_base2,sep='')
                tryCatch({
                        ncbi_web <- read_html(ncbiurl)
                }, error = function(e){return(outputframe)})
                cat(' - NCBI data retrieved')
                
                # get chromosome and bp location from ncbi
                chr_key <- '.species_name~ dd span:nth-child(1)'
                chr_data <- list()
                chr_data_html <- html_nodes(ncbi_web,chr_key)
                chr_data <- html_text(chr_data_html)
                chr_data <- chr_data[grepl('chr',chr_data)]
                
                # length will be 0 if data not retrieved
                # turn 'chr9:1234' into a list with '9' and '1234'
                # use [[]] to get into the list index
                if(length(chr_data)==1){
                        chr_data <- str_remove(chr_data,'chr')
                        # returns a list, so indexing will be different
                        chr_data <- strsplit(chr_data,':')
                        chr <- chr_data[[1]][1]
                        bp <- chr_data[[1]][2]  
                }else{
                        chr <- NA
                        bp <- NA
                }
                
                if (chr %in% c('X','23',23)){
                        x_detected <- x_detected+1
                }
                
                # get gene and consequence from ncbi
                gene_key <- '.usa-width-one-half+ .usa-width-one-half dd > span'
                gene_data <- list()
                gene_data_html <- html_nodes(ncbi_web,gene_key)
                gene_data <- html_text(gene_data_html)
                
                if(length(gene_data)==1){
                        # sometimes ncbi records 2 locations
                        # if a random loci location is detected, will try an alternative value
                        # if alternative gives no result, revert to original result
                        if(grepl('LOC',gene_data)){
                                gene_backup <- gene_data
                                gene_key <- '.usa-grid-full .usa-width-one-half+ .usa-width-one-half div:nth-child(1)'
                                gene_data_html <- html_nodes(ncbi_web,gene_key)
                                gene_data <- html_text(gene_data_html)
                                if (length(gene_data)==0){
                                        gene_data <- gene_backup
                                }
                        }
                        gene_data <- strsplit(gene_data,' : ')
                        gene <- gene_data[[1]][1]
                        consequence <- gene_data[[1]][2]
                        # replace spaces with underscores to prevent future column count problems
                        consequence <- gsub(' ','_',consequence)
                }else{
                        gene <- NA
                        consequence <- NA
                }
                cat(' and processed')

                # get alleles and frequencies in LWK (and other populations?) from ensembl
                # this bit is mostly copy/pasted from the ensembl rest api examples
                pagecontent <- RETRY('GET',ensemblurl, content_type("application/json"), times = 10)
                stop_for_status(pagecontent)
                fulldata <- fromJSON(toJSON(content(pagecontent)))
                cat(' - ENSEMBL data retrieved')

                # identify major (a1) and minor (a2) alleles
                # a2 deletions are recorded as '-'
                # but then the alleles in $populations are recorded as e.g. CC and C
                # need to account for this?
                # focus on first population in pop_codes for our reference
                # unlist the dataframe for easier manipulation and ordering
                # order in descending frequency
                # assume most frequent is our major allele, but leave clause for if a1 == a2
                a2 <- fulldata$minor_allele
                if (length(a2)==0){
                        a2 <- NA
                }
                pop1_name <- paste('1000GENOMES:phase_3:',pop_codes[1], sep='')
                alleles <- fulldata$populations[fulldata$populations$population == pop1_name,]
                if (nrow(alleles)==0){
                        some_data_not_in_1000genomes <- 1
                        a1 <- fulldata$mappings$ancestral_allele[[1]]
                }else{
                        alleles <- as.data.frame(lapply(alleles,unlist))
                        alleles <- alleles[order(-alleles$frequency),]
                        a1 <- alleles$allele[1]
                        if (nrow(alleles)>=2 & !is.na(a2) & a1 == a2){
                                a1 <- alleles$allele[2]
                        }
                        if (nrow(alleles)>=2 & is.na(a2)){
                                a2 <- alleles$allele[2]
                        }
                }
                
                newrow<-c(newrow, gene, chr, bp, consequence,a1,a2)
                
                
                # get 4 columns (frequency, allele_count, allele, population), where LWK is in population
                # presumably only the main two a1 and a2 will be present in the data, not other alt alleles
                # get freq of major allele and use that to calculate freq of minor allele. only report a2 freq
                # this is because there is no a2 data if a2 freq == 0, but we can rely on a1
                # also presuming there is no freak population which only has a2 and no a1
                # also take the allele counts while we're at it
                
                for (pop in pop_codes){
                        pop_name <- paste('1000GENOMES:phase_3:',pop, sep='')
                        pop_rows <- fulldata$populations[fulldata$populations$population == pop_name,]
                        if (nrow(pop_rows)>0){
                                pop_a1freq <- round(pop_rows$frequency[pop_rows$allele==a1][[1]],3)
                                pop_a1count <- pop_rows$allele_count[pop_rows$allele==a1][[1]]
                                
                                pop_a2freq <- round(1-pop_a1freq,3)
                                if (pop_a2freq == 0){
                                        pop_a2count <- 0
                                }else if (!is.na(a2)){
                                        pop_a2count <- pop_rows$allele_count[pop_rows$allele==a2][[1]]
                                }else{
                                        pop_a2count <- NA
                                }
                        }else{
                                pop_a1count <- NA
                                pop_a2count <- NA
                                pop_a2freq <- NA
                        }
                        
                        newrow <- c(newrow,pop_a2freq,pop_a1count,pop_a2count)
                }
                # }
                
                cat(' and processed.')
                outputframe <- rbind(outputframe,newrow)        
        }
        pop_headers <- c()
        pop_suffix <- c('_A2freq','_A1count','_A2count')
        for (pop in pop_codes){
                pop_headers <- c(pop_headers,paste(pop,pop_suffix,sep=''))
        }
        columns <- c('snp', 'gene', 'chr', 'bp_loc', 'consequence','A1','A2',pop_headers)
        colnames(outputframe) <- columns
        
        # warnings disclaimer and finish
        cat('\n\nProcess finished!\n')
        if (some_data_not_in_1000genomes == 1){
                cat('\nIf 1000 genomes data was not available, A1 represents the ancestral allele.\n')
        }
        if(x_detected>0){
                cat('\n*** There were',x_detected,'SNPs found on the X chromosome.')
                cat('\n*** Ensembl counts X alleles as is with no adjustments, where Females have 2 allele counts and Males only have 1.')
                cat('\n*** Final X allele counts are a sum of diploid Female counts and haploid Male counts.\n')
        }
        cat('\nIf you received any warnings of unused connections, some info may be duplicated.')
        cat('\nIn this case you should run the function again or search the duplicated info manually.')
        cat('\nThis function does not support Y chromosome allele count adjustment.\n\n')
        return(outputframe)
}
