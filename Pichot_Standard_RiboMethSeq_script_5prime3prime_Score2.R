library(ggplot2)
library(gridExtra)

rm(list=ls(all=TRUE))

####### Input Area #######

type <- list("5.8S", "18S", "28S")		# rRNA list to study
extDataDir <-"/scratch/fmorandi/internal/Cheyenne/RNA_mods/RiboMethMLS/pipeline_out/benchmark/09_coverage/"		# Path to the samples
ResultsDir <-"/scratch/fmorandi/internal/Cheyenne/RNA_mods/RiboMethMLS/results_pichot_w6/"	# Path to the results directory (a directory is created if needed)

win_d = 6
weights = c(1, 0.9, 0.8, 0.7, 0.6, 0.5) # Corresponding to |offset| 1:6

#PLACE Hsapiens_rRNA.csv (table with known methylated positions) in the working folder
dir.create(ResultsDir)
setwd(ResultsDir)

####### PROCESSING #######

DataFiles <- dir(extDataDir, full.names = FALSE, pattern="*5p.hist")
snames = str_remove(DataFiles, "_5p.hist")

# Import the reference table
ref_Hs <- read.table("../Hsapiens_rRNA.csv", sep="\t", header=T)
ref_Hs$identity <- paste0 (ref_Hs$identity, "_Hs")
ref_Hs <- na.omit(ref_Hs)


#READING local DATA into separate dataframes


for (y in type) {
  for (z in snames) {
    SampleDir <- paste0(ResultsDir, z)
    dir.create (SampleDir, showWarnings = FALSE)
    
    results <-NA
    
    miR_file <- paste (extDataDir, z, "_5p.hist", sep ="")
    
    #reading file from csv with names of colums and rows
    sample=fread(miR_file, data.table=F)
    colnames(sample) = c("seq", "position", "counts")
    sample = subset(sample, seq == y)
    sample$seq <- NULL
    assign(paste0(z),sample)
    print (head(z))

    rnames <- sample$position
    row.names(sample) <- rnames		
    
    n <- max(sample$position,na.rm = TRUE)	
    
    table <- data.frame (position = 1:n)	# Completing positions where no 5 prime counts has been found
    results <- merge (sample, table, by="position", all=TRUE)
    
    
    results$counts [is.na(results$counts)] <- 1	# Change all NA counts values by 1 (otherwise, the script crashes)
    results$counts [results$counts == 0] <- 1	# Change all NA counts values by 1 (otherwise, the script crashes)
    
    results$ratio <- NA
    
    for (i in 2:n) {results$ratio[i] = (results$counts[i]/results$counts[i-1])}		
    
    results$around <- NA
    for (i in (win_d+1):n) {
      j <- i-win_d
      k <- i-1 
      l <- i+1 
      m <- i+win_d
      results$around[i] = (1 - results$ratio[i]/(mean(results$ratio[j:k])+ mean (results$ratio[l:m])))}
    
    # Not used in Pichot code
    # results$deviation <- NA
    # for (i in 4:n) {
    #   j <- i-3 
    #   k <- i-1 
    #   l <- i+1 
    #   m <- i+3
    #   results$deviation[i] = (1 - results$around[i]/(sd(results$around[j:k])+ sd(results$around[l:m])))}
    
    results$ratio2 <- NA	
    for (i in 2:n) {results$ratio2[i] = 1/results$ratio[i]}		# Inverse du premier ratio
    
    
    results$around2 <- NA
    for (i in (win_d+1):n) {
      j <- i-win_d
      k <- i-1 
      l <- i+1 
      m <- i+win_d
      results$around2[i] = (1 - results$ratio2[i]/(mean(results$ratio2[j:k])+ mean (results$ratio2[l:m])))}
      
    results$cumul <- NA
    for (i in (win_d+1):n) {results$cumul[i] = (results$around[i]+results$around2[i+1])/2}
    
    results$mean <- NA
    for (i in (win_d+1):n) {results$mean[i] = (results$around[i]+results$cumul[i])/2}	
    
    results$max <- NA
    for (i in (win_d+1):n) {results$max[i] = max(results$around[i],results$cumul[i])}
    
    results$scoreA <- NA
    for (i in (win_d+1):n) {
      j = i-win_d
      k = i-1
      l = i+1
      m = i+win_d
      results$scoreA[i] = 1-(2*results$counts[i]+1)/(0.5*abs(mean(results$counts[j:k])-sd(results$counts[j:k]))+results$counts[i]+0.5*abs(mean(results$counts[l:m])-sd(results$counts[l:m])))
    }	
    
    results$scoreB <- NA
    for (i in (win_d+1):n) {
      e = i-win_d
      f = i-1
      j = i+1
      k = i+win_d
      # results$scoreB[i] = abs(results$counts[i]-0.5*((results$counts[e]*0.9+results$counts[f]*1)/(0.9+1)+(results$counts[j]*1+results$counts[k]*0.9)/(0.9+1)))/(results$counts[i]+1)}
      results$scoreB[i] = abs(
        results$counts[i]-0.5*(
          sum(results$counts[e:f] * weights[win_d:1]) / sum(weights[win_d:1]) + 
          sum(results$counts[j:k] * weights[1:win_d]) / sum(weights[1:win_d])
        )) / (results$counts[i]+1)}
    
    results$scoreC <- NA

    for (i in (win_d+1):n) {
      e = i-win_d
      f = i-1
      j = i+1
      k = i+win_d
      # results$scoreC[i] = 1-results$counts[i]/(0.5*((results$counts[e]*0.9+results$counts[f]*1)/(0.9+1)+(results$counts[j]*1+results$counts[k]*0.9)/(0.9+1)))}
      results$scoreC[i] = 1 - results$counts[i] / (
        0.5*(
          sum(results$counts[e:f] * weights[win_d:1]) / sum(weights[win_d:1]) + 
          sum(results$counts[j:k] * weights[1:win_d]) / sum(weights[1:win_d])
        )
      )
    }
      
    write.table (results, file=paste(SampleDir,"/Treatment_",z,"_", y,".csv",sep=""), sep = " ", row.names = FALSE)
    
    results <- na.omit (results)
    
    # Filtering positions with low 5/3 prime coverage to minimize false positives hits
    
    mean <- mean (results$counts)
    seuil <- 0.05 * mean
    
    n <- length (results$counts)
    i <- 1 
    j <- 1
    while (i <= n){
    	if (results$counts[i] < seuil){
    		j <- i
    		while ((results$counts[j] < seuil) & (j < n)){
    			j <- j+1
    		}
    		if (j-i > 4) {
    			results$counts[i:j] <- NA
    			i <- j+1
    			print (paste0("DELETE_", z, "_", y))
    		}
    		else {
    			i <- i+1
    	}	}
    	else {
    	i <- i+1
    	}
    } 
    
    results <- na.omit(results)
    
    results_mean <- data.frame (position = results$position, mean = results$mean)
    results_mean <- results_mean [order (results_mean$mean, decreasing = TRUE),]
    results_scoreA <- data.frame (position = results$position, scoreA = results$scoreA)
    results_scoreA <- results_scoreA [order (results_scoreA$scoreA, decreasing = TRUE),]
    results_scoreB <- data.frame (position = results$position, scoreB = results$scoreB)
    results_scoreB <- results_scoreB [order (results_scoreB$scoreB, decreasing = TRUE),]
    results_scoreC <- data.frame (position = results$position, scoreC = results$scoreC)
    results_scoreC <- results_scoreC [order (results_scoreC$scoreC, decreasing = TRUE),]
    
    ref_Hs_type <- ref_Hs[grep (paste0('^',y), ref_Hs$type), ]
    score_mean <- merge (results_mean, ref_Hs_type, by="position", all = TRUE)
    score_mean <- score_mean[order(score_mean$mean, decreasing = TRUE),]
    scoreA <- merge (results_scoreA, ref_Hs_type, by="position", all = TRUE)
    scoreA <- scoreA[order(scoreA$scoreA, decreasing = TRUE),]
    scoreC <- merge (results_scoreC, ref_Hs_type, by="position")
    
    names (results_mean) [2] <- paste0 ("mean.", z)
    names (results_scoreA) [2] <- paste0 ("ScoreA.", z)
    
    write.table (score_mean, file = paste0(SampleDir, "/Score_mean_", y, ".csv"), sep = " ", row.names=FALSE)
    write.table (scoreA, file = paste0(SampleDir, "/Score_A_", y, ".csv"), sep = " ", row.names=FALSE)
    write.table (scoreC, file = paste0(SampleDir, "/Score_C_", y, ".csv"), sep = " ", row.names=FALSE)
    
    n = length (score_mean$position)
    score_mean$mean_rank <- 1:n
    score_mean$type <- NULL
    score_mean$identity <- NULL
    scoreA$scoreA_rank <- 1:n
    scoreA$type <- NULL
    scoreA$identity <- NULL
    
    graphe <- merge (score_mean, scoreA, by = "position")
    graphe <- merge (graphe, ref_Hs_type, by= "position", all = TRUE)
    Nm <- graphe[grep("[AGUCP]m", graphe$identity),]
    Psi <- graphe[grep ("Psi", graphe$identity),]
    MetBase <- graphe[grep ("^m",graphe$identity),]
    N <- graphe[is.na(graphe$identity),]
    
    setwd(SampleDir)
    
    theme0 <- function(...) theme( legend.position = "none",
                                   panel.background = element_blank(),
                                   panel.grid.major = element_blank(),
                                   panel.grid.minor = element_blank(),
                                   panel.margin = unit(0,"null"),
                                   axis.ticks = element_blank(),
                                   axis.text.x = element_blank(),
                                   axis.text.y = element_blank(),
                                   axis.title.x = element_blank(),
                                   axis.title.y = element_blank(),
                                   axis.ticks.length = unit(0,"null"),
                                   axis.ticks.margin = unit(0,"null"),
                                   panel.border=element_rect(color=NA),...)
    
    p1 <- ggplot (Nm, aes(x = scoreA, y = mean)) + 
      xlim(0,1) +
      ylim(0,1) +
      geom_point(alpha = 0.75, colour = "deepskyblue") + 
      geom_point(data = N, alpha = 0.5, colour = "grey", size = 0.2) + 
      geom_point(data = Psi, alpha = 0.5, colour = "red") +
      theme_bw()
    
    p2 <- ggplot (Nm, aes(scoreA)) + 
      xlim(0,1) + 
      geom_density(alpha = 0.75, fill = "deepskyblue", colour = "deepskyblue") + 
      geom_density(data = N, alpha = 0.5, fill = "grey", colour = "grey") + 
      geom_density(data = Psi, alpha = 0.5, fill = "red", colour = "red") +
      theme_void()
    
    p3 <- ggplot (graphe, aes(mean)) + 
      xlim(0,1) + 
      coord_flip() +
      geom_density(data = Nm, alpha = 0.75, fill = "deepskyblue", colour="deepskyblue") + 
      geom_density(data = N, alpha = 0.5, fill = "grey", colour="grey") + 
      geom_density(data = Psi, alpha = 0.5, fill = "red", colour="red") +
      theme_void()
    
    p=p2+plot_spacer()+p1+p3+plot_layout(nrow=2, widths = c(3,1), height=c(1,3))
    ggsave (plot=p, filename = paste0 ("Density+plot_2_score_", y, "_", z, ".pdf"), width=5, height=5)
  
  }
}
