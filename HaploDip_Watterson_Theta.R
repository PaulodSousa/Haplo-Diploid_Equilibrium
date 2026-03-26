library(data.table)
library(dplyr)
library(vcfR)

setwd("/home/paulos/PhD/Haplo-Dip_Model/Fake_data/")
# Import vcf
vcf <- read.vcfR("Caenea_FAKE_1contig_1pop.vcf")
# get only the gen# get only the genotypes from vcf file
gt_matrix <- extract.gt(vcf, element = "GT", as.numeric = F)
head(gt_matrix)

# get positions and contigs (for sliding windows)
contig_vector <- vcf@fix[, "CHROM"]
positions <- as.numeric(vcf@fix[, "POS"])

remove(vcf)

# Get pop file
PopFile <- read.csv("Caenea_PopFile_Fake.txt", sep="\t", header= F, row.names = NULL)
head(PopFile)

# only two columns, one with indv names and other with populations names
colnames(PopFile) <- c("ID", "Pop")

head(PopFile)
# check if names from Popfile match names from vcf
colnames(gt_matrix)==PopFile$ID

# function to check if there are alternative alleles in each site (row)
is.polymorphic <- function(site_genotype) {
  # Remove NAs and keep only valid genotypes
  valid_genotypes <- c("0/0", "0/1", "1/0", "1/1",
                       "0|0", "0|1", "1|0", "1|1",
                       "0", "1")
  site_genotype.clean <- site_genotype[site_genotype %in% valid_genotypes]
  
  unique_gts <- unique(site_genotype.clean)
  
  Alt.Alleles <- sum(unique_gts %in% c("0/1", "1/0", "1/1",
                                       "0|1", "1|0", "1|1",
                                       "1"))
  if (Alt.Alleles > 0) {
    poly <- 1
  } else {
    poly <- 0
  }
  return(poly)
}

# function to compute Watterson's Theta, inside it calls the is.polymorphic() function
compute_WTheta_W <- function(geno.data, pop.file, contigs, positions, window.size) {
  
  all_results <- list()
  pops <- unique(pop.file$Pop)
  
  # for each population
  for (pop in pops) {
    
    cat("Processing population:", pop, "\n")
    
    # Get the sample names for the populations
    pops_samples <- pop.file$ID[pop.file$Pop == pop]
    gt_matrix_pop <- geno.data[, pops_samples, drop = FALSE]
    
    df <- data.table(
      contig = contigs, 
      pos = positions, 
      gt_matrix_pop
    )
    
    df$order <- seq_len(nrow(df)) # Preserve original row order
    
    pop_results <- list()
    
    # for each contig do
    for(contig_name in unique(df$contig)) {
      cat("  Contig:", contig_name, "\n")
      
      contig_data <- df[contig == contig_name]
      
      # Sort by genomic position
      setorder(contig_data, pos)
      
      # Define window start and end
      contig_start <- min(contig_data$pos)
      contig_end <- max(contig_data$pos)
      window_starts <- seq(contig_start, contig_end, by = window.size)
      
      results_list <- vector("list", length(window_starts))
      idx <- 1
      
      # for each window
      for (start_pos in window_starts) {
        end_pos <- start_pos + window.size - 1
        # Get rows in this window
        window_rows <- contig_data[pos >= start_pos & pos <= end_pos]
        
        if (nrow(window_rows) == 0) next  # Skip empty windows
        
        # Extract only genotype columns (excluding contig, pos, order)
        gt_window <- as.matrix(window_rows[, setdiff(names(window_rows),
                                                     c("contig", "pos", "order")), with = FALSE])
        
        # Flatten the genotype matrix for counting
        gt_flat <- as.vector(gt_window)
        
        # Fun part
        # Apply to each site (row) of the window to get logical vector
        polymorphic_sites <- apply(gt_window, 1, is.polymorphic)
        
        # Count segregating sites
        K <- sum(polymorphic_sites)
        
        # how many diploid sites
        DiploidSites <- sum(gt_flat %in% c("0/0", "0|0",
                                           "0/1", "0|1",
                                           "1/0", "1|0",
                                           "1/1", "1|1"))
        ## how many haploid positions
        HaploidSites <- sum(gt_flat %in% c("0", "1"))
        
        TotalSites <- (2*DiploidSites + HaploidSites)
        
        
        # Harmonic number
        a_n <- sum(1 / (1:(TotalSites - 1)))
        
        # Watterson's theta
        theta_watterson <- K / a_n
        
        # Per-site theta
        theta_per_site <- theta_watterson * (1/TotalSites)
           
        results_window <- data.table(
          Pop = pop, # which population
          Contig = contig_name, # which contig
          Window_starts = start_pos, # starting position of window
          Window_ends = end_pos, # ending position of window 
          N_sites = TotalSites, # number of valid sites in the window
          K_sites = K, # number of segregating sites in the window
          Theta = theta_per_site # Per-site theta of the window
        )
        
        results_list[[idx]] <- results_window
        idx <- idx + 1
        
        # Clear window-specific objects
        rm(gt_window, gt_flat, window_rows)
        #gc(verbose = FALSE)
      }
      contig_results <- rbindlist(results_list[!sapply(results_list, is.null)])
      pop_results[[length(pop_results) + 1]] <- contig_results
      
      # Clear contig data
      rm(contig_data)
     # gc(verbose = FALSE)
    }
    all_results[[pop]] <- rbindlist(pop_results)
    # Clear population data
    rm(gt_matrix_pop, df, results_list)
  #  gc(verbose = FALSE)
  }
  
  final_output <- rbindlist(all_results)
  return(final_output)
}

df <- compute_WTheta_W(geno.data = gt_matrix, pop.file = PopFile, contigs = contig_vector,
                       positions = positions, window.size = 10000)
head(df)

library(matrixStats)
# Weighted Mean and SD for each population
summary_df <- df %>% group_by(Pop) %>% summarise(
  # weighted mean and sd of genetic diversity
  wMean.Theta = weighted.mean(Theta, N_sites, na.rm = T),
  wSD.Theta = weightedSd(Theta, N_sites, na.rm =T),
)
