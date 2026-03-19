#### DATA LOADING ####

rms_load_seqs = function(fasta_path) {
  tmp = readDNAStringSet(fasta_path)
  seqs = list(
    "seq" = c(),
    "pos" = c(),
    "letter" = c()
  )
  for (s in names(tmp)) {
    seq = str_extract(s, "^(.*) ", group=1)
    letters = unlist(strsplit(as.character(tmp[s]), ""))
    seqs$seq = c(seqs$seq, rep(seq, length(letters)))
    seqs$pos = c(seqs$pos, 1:length(letters))
    seqs$letter = c(seqs$letter, letters)
  }
  seqs = data.frame(seqs)
  rownames(seqs) = NULL
  return(seqs)
}

rms_load_coverage = function(cov_path, fasta_path, pattern="(.*)", transcript_subset=c("18S", "28S", "5.8S")) {
  seqs = rms_load_seqs(fasta_path)
  
  dataset = list()
  # "*_5p.hist", "(.*)_5p.hist"
  files = sort(dir(cov_path, pattern=pattern))
  for (f in files) {
    sname = str_extract(f, pattern, group=1)
    
    cov = fread(paste(cov_path, f, sep="/"), data.table = F)
    colnames(cov) = c("seq", "pos", "raw")
    cov = merge(cov, seqs) %>%
      arrange(seq, pos) %>%
      dplyr::filter(seq %in% transcript_subset)
    
    dataset[[sname]] = list("cov"= cov)
  }
  return(dataset)
}

#### SINGLE SAMPLE PIPELINE ####

rms_normalize = function(data, C) {
  cov = data$cov # Input coverage df
  cov2 = data.frame() # Output coverage df
  seqs = unique(cov$seq) # Names of transcripts in data
  sfs = rep(1, length(seqs)) # Output scale factor vector
  names(sfs) = seqs
  for (this_seq in seqs) {
    this_cov = cov[cov$seq == this_seq, ]
    sf = median(this_cov$raw[this_cov$raw != 0])
    this_cov$norm = log1p(C * (this_cov$raw / sf))
    cov2 = rbind(cov2, this_cov)
    sfs[this_seq] = sf
  } 
  data$cov = cov2
  data$median_nz = sfs
  data$scaleC = C
  return(data)
}

rms_fit_baseline = function(data, w_size, degree, kernel) {
  seqs = unique(data$cov$seq) # Names of transcripts in data
  cov2 = data.frame() # Output coverage df
  for (this_seq in seqs) {
    this_cov = data$cov[data$cov$seq == this_seq, ]
    nn = w_size / nrow(this_cov)
    fit = locfit.robust(norm ~ lp(pos, deg=degree, nn=nn), kern=kernel, data=this_cov)
    this_cov$baseline = predict(fit, this_cov$pos)
    this_cov$resid = this_cov$norm - this_cov$baseline
    cov2 = rbind(cov2, this_cov)
  }
  data$cov = cov2
  return(data)
}

rms_fit_baseline_for_quant = function(data, w_size, degree, kernel, mod_sites) {
  seqs = unique(data$cov$seq) # Names of transcripts in data
  cov2 = data.frame() # Output coverage df
  for (this_seq in seqs) {
    this_cov = data$cov[data$cov$seq == this_seq, ]
    this_mask = !mod_sites[data$cov$seq == this_seq]
    # this_mask = pmax(1e-1,  this_mask * 1) # Exactly 0 weight crashes
    nn = w_size / nrow(this_cov)
    fit = locfit(raw+0.1 ~ lp(pos, deg=degree, nn=nn), kern=kernel, data=this_cov, family="qgamma", subset=this_mask)
    this_cov$baseline_quant = pmax(0, predict(fit, this_cov$pos)-0.1)
    this_cov$quant = 1 - pmin(1, this_cov$raw / this_cov$baseline_quant)
    cov2 = rbind(cov2, this_cov)
  }
  data$cov = cov2
  return(data)
}

rms_detect_sites = function(data) {
  # Done globally, across all transcripts
  sigma = 1.4826 * median(abs(data$cov$resid)) # Scaling factor needed to convert MAD to sigma for gaussian
  data$sigma = sigma
  data$cov$zscore = data$cov$resid / sigma
  z = data$cov$zscore
  z_pos = z[z >= 0]
  z_mirror = c(z_pos, -z_pos)
  ecdf0 = ecdf(z_mirror)
  pmin_emp = 1 / (nrow(data$cov) + 1) # Min possible pvalue
  data$cov$pval = pmax(pmin_emp, ecdf0(data$cov$zscore)) # One sided test
  data$cov$padj = p.adjust(data$cov$pval, method="BH")
  data$cov$call = ifelse(data$cov$padj < 0.05, "Modified", "Unmodified")
  return(data)
}

rms_resolve_psi = function(data, cdf_smooth, psi_odds) {
  pmin_emp = 1 / (2781 + 1) # Min possible pvalue. 2781 = number of points used to estimate cdf_smooth
  p_psi = approx(cdf_smooth$zscore, cdf_smooth$p, xout=data$cov$zscore, yleft = 0, yright = 1)$y
  data$cov$p_psi = pmax(pmin_emp, p_psi)
  data$cov$pval2 = data$cov$p_psi * (psi_odds / (1+psi_odds)) + data$cov$pval * (1 / (1+psi_odds))

  data$cov[data$cov$letter != "T", "p_psi"] = NA
  data$cov[data$cov$letter != "T", "pval2"] = data$cov[data$cov$letter != "T", "pval"]
  data$cov$padj_psi = p.adjust(data$cov$p_psi, method="BH")
  data$cov$padj2 = p.adjust(data$cov$pval2, method="BH")
  return(data)
}

rms_detection_pipeline = function(data, scaleC=10, baseline_window=9, 
                                  baseline_degree=1, baseline_kernel="tria",
                                  psi_odds=0.09644195, cdf_psi=NULL) {
  data = rms_normalize(data, scaleC)
  data = rms_fit_baseline(data, baseline_window, baseline_degree, baseline_kernel)
  data = rms_detect_sites(data)
  if (!is.null(cdf_psi)) {
    data = rms_resolve_psi(data, cdf_psi, psi_odds)
  }
  return(data)
}

#### AGGREGATION PIPELINE ####

rms_combine_pvals = function(dataset, f, alpha) {
  out = dataset[[1]]$cov[, c("seq", "pos")]
  
  all_pvals = list()
  for (sname in names(dataset)) {
    stopifnot(all.equal(dataset[[sname]]$cov$seq, out$seq))
    stopifnot(all.equal(dataset[[sname]]$cov$pos, out$pos))
    all_pvals[[sname]] = unlist(dataset[[sname]]$cov$pval)
  }
  all_pvals = do.call(rbind, all_pvals)
  # Fisher improved AUC but is not calibrated because pvals are not independent
  # out$pval = pchisq(-2 * colSums(log(all_pvals)), 2*dim(all_pvals)[1], lower.tail = FALSE)
  # Min-p is also too anticonservative
  # out$pval = apply(all_pvals, 2, min)
  # Bonferroni is way too strict as usual
  # out$padj = pmin(1, out$pval * nrow(all_pvals))
  # Let's require sig for at least a certain fraction of samples
  out$nsig = colSums(all_pvals < alpha)
  nmin = nrow(all_pvals)*f
  out$call = ifelse(out$nsig >= nmin, "Modified", "Unmodified")
  return(out)
}

# dip_cover = function(dataset, f=0.33, alpha=0.05) {
#   out = rms_combine_pvals(dataset, f=f, alpha=alpha)
#   mod_sites = out$call == "Methylated" # Dips are excluded from quant baseline fit
#   for (sname in names(dataset)) {
#     dataset[[sname]] = rms_fit_baseline_for_quant(dataset[[sname]], 3, 1, "tria", mod_sites)
#     out[, sname] = dataset[[sname]]$cov$quant
#   }
#   out = out[out$call == "Methylated", ]
#   dataset$quants = out
#   return(dataset)
# }

dip_cover = function(dataset, scaleC=10, baseline_window=9, 
                     baseline_degree=1, baseline_kernel="tria",
                     psi_odds=0.09644195, cdf_psi=NULL, 
                     f=0.33, alpha=0.05,
                     quant_window=3, quant_degree=1, quant_kernel="tria") {
  for (sname in names(dataset)) {
    dataset[[sname]] = rms_detection_pipeline(dataset[[sname]], scaleC=scaleC, baseline_window=baseline_window, 
                                              baseline_degree=baseline_degree, baseline_kernel=baseline_kernel,
                                              psi_odds=psi_odds, cdf_psi = cdf_psi) # Use default prior
  }
  
  out = rms_combine_pvals(dataset, f=f, alpha=alpha)
  mod_sites = out$call == "Modified" # Dips are excluded from quant baseline fit
  for (sname in names(dataset)) {
    dataset[[sname]] = rms_fit_baseline_for_quant(dataset[[sname]], quant_window, quant_degree, quant_kernel, mod_sites)
    out[, sname] = dataset[[sname]]$cov$quant
  }
  return(list(
    dataset = dataset,
    quants  = out[out$call == "Modified", ]
  ))
}

#### DIAGNOSTICS ####

rms_diagnostics_acf = function(data, transcript, plot=T) {
  data_sset = data$cov[data$cov$seq == transcript, ]
  acf_before = acf(data_sset$norm, plot=F, lag.max=10)
  acf_after = acf(data_sset$resid, plot=F, lag.max=10)
  tmp = rbind(
    data.frame("offset" = acf_before$lag,  "acf" = acf_before$acf, "label" = "Norm. coverage"),
    data.frame("offset" = acf_after$lag,  "acf" = acf_after$acf, "label" = "Residuals")
  ) %>%
    mutate(label = factor(label, levels=c("Norm. coverage", "Residuals")))
  if (plot) {
    p = ggplot(tmp, aes(offset, acf, fill=label))+
      geom_bar(stat="identity", position="dodge")+
      labs(x="Distance", y="Autocorrelation", fill="")+
      ggtitle(sprintf("Autocorrelation of %s coverage", transcript))
    print(p)
  }
  
  if (plot) {
    out = list(
      "data" = tmp,
      "plot" = p
      )
    return(out)
  } else {
    return(tmp)
  }
}

rms_diagnostics_pos_independence = function(data, transcript, plot=T, w_size = 100, ignore=NULL) {
  # Consider removing mod sites first, if known
  data_sset = data$cov
  if (!is.null(ignore)) {
    data_sset = data_sset[!ignore, ]
  }
  data_sset = data_sset[data_sset$seq == transcript, ]
  
  tmp = data_sset %>%
    arrange(pos) %>%
    mutate(
      q10 = slide_dbl(zscore, ~quantile(.x, 0.10), .before = w_size, .after = w_size),
      q50 = slide_dbl(zscore, ~quantile(.x, 0.50), .before = w_size, .after = w_size),
      q90 = slide_dbl(zscore, ~quantile(.x, 0.90), .before = w_size, .after = w_size)
    )
  if (plot) {
    p1=ggplot(tmp, aes(pos, norm))+
      geom_col(width=1, fill="#6C5E6B")+
      labs(x = "Position", y = "Norm. coverage")+
      scale_x_continuous(expand=expansion(0))+
      theme(axis.title.x = element_blank(),
            axis.text.x = element_blank())
    p2=ggplot(tmp, aes(x = pos)) +
      geom_col(aes(y=zscore), width=1, fill="#6C5E6B")+
      geom_line(aes(y = q10), color = "#00729E", linetype="dashed", linewidth=0.5) +
      geom_line(aes(y = q50), color = "#F65653", linetype="dashed", linewidth=0.5) +
      geom_line(aes(y = q90), color = "#00729E", linetype="dashed", linewidth=0.5) +
      labs(x = "Position", y = "Z-score")+
      scale_x_continuous(expand=expansion(0))
    print(p1/p2)
  }
  
  if (plot) {
    out = list(
      "data" = tmp,
      "plot" = p1/p2
    )
    return(out)
  } else {
    return(tmp)
  }
}

rms_diagnostics_baseline_independence = function(data, transcript, plot=T, ignore=NULL) {
  # Consider removing mod sites first, if known
  data_sset = data$cov
  if (!is.null(ignore)) {
    data_sset = data_sset[!ignore, ]
  }
  data_sset = data_sset[data_sset$seq == transcript, ]
  
  bin_max = ceiling(max(data_sset$baseline)*2)/2 # Smallest 0.5 wide bin edge larger than max
  tmp = data_sset %>%
    mutate(baseline = pmax(baseline, 0)) %>%
    mutate(baselineBin = cut(baseline, seq(0, bin_max, 0.5), include.lowest=T)) %>%
    group_by(baselineBin) %>%
    summarize(
      sd = sd(zscore),
      q10 = quantile(zscore, 0.10),
      q50 = median(zscore),
      q90 = quantile(zscore, 0.90)) %>%
    mutate(bin_floor = as.numeric(str_extract(baselineBin, "^(\\[|\\()([0-9\\.]+),", group=2))) %>%
    mutate(bin_ceil = as.numeric(str_extract(baselineBin, "^(\\[|\\()([0-9\\.]+),([0-9\\.]+)]", group=3))) %>%
    mutate(bin_center = (bin_ceil+bin_floor)/2)
  if (plot) {
    p=ggplot()+
      geom_point(data=data_sset, aes(baseline, zscore), size=0.5, color="#6C5E6B")+
      geom_line(data=tmp, aes(bin_center, q10), color = "#00729E", linetype="dashed", linewidth=1) +
      geom_line(data=tmp, aes(bin_center, q50), color = "#F65653", linetype="dashed", linewidth=1) +
      geom_line(data=tmp, aes(bin_center, q90), color = "#00729E", linetype="dashed", linewidth=1)
    print(p)
  }
  if (plot) {
    out = list(
      "data" = tmp,
      "plot" = p
    )
    return(out)
  } else {
    return(tmp)
  }
}

rms_diagnostics_symmetry = function(data, transcript, plot=T, ignore=NULL) {
  # Consider removing mod sites first, if known
  data_sset = data$cov
  if (!is.null(ignore)) {
    data_sset = data_sset[!ignore, ]
  }
  data_sset = data_sset[data_sset$seq == transcript, ]
  
  z = data_sset$zscore
  z_pos = z[z >= 0]
  z_mirror = c(z_pos, -z_pos)
  dens1 = density(z, bw=0.5)
  dens2 = density(z_mirror, bw=0.5)
  fx = function(dens, z) approx(dens$x, dens$y, z, rule=2)$y
  zs = seq(-20, 20, 0.5)
  tmp = data.frame(
    "zscore" =zs, 
    "Actual" = fx(dens1, zs),
    "Mirrored" = fx(dens2, zs))
  if (plot) {
    p=tmp %>%
      pivot_longer(cols=-zscore) %>%
      mutate(name = factor(name, levels=c("Actual", "Mirrored")))%>%
      ggplot(., aes(zscore, value, color=name, linetype=name))+
      geom_line(linewidth=1)+
      scale_color_manual(values=c("#00729E", "#F65653"))+
      theme(legend.position = "bottom",
            legend.direction = "horizontal")
    print(p)
  }
  if (plot) {
    out = list(
      "data" = tmp,
      "plot" = p
    )
    return(out)
  } else {
    return(tmp)
  }
  
}

rms_diagnostics_transcripts = function(data, transcripts = "all", plot=T, ignore=NULL) {
  # Consider removing mod sites first, if known
  data_sset = data$cov
  if (!is.null(ignore)) {
    data_sset = data_sset[!ignore, ]
  }
  if (length(transcripts) == 1 && transcripts == "all") {
    transcripts = unique(data_sset$seq)
  }
  
  fx = function(dens, z) approx(dens$x, dens$y, z, rule=2)$y
  zs = seq(-20, 20, 0.5)
  tmp = data.frame("zscore" = zs)
  for (tr in transcripts) {
    dens = density(data_sset[data_sset$seq == tr, "zscore"], bw=0.5)
    tmp[, tr] = fx(dens, zs)
  }
  if (plot) {
    p = tmp %>%
      pivot_longer(cols=-zscore) %>%
      ggplot(., aes(zscore, value, color=name, linetype=name))+
      geom_line(linewidth=1)+
      theme(legend.position = "bottom",
            legend.direction = "horizontal")
    print(p)
  }
  if (plot) {
    out = list(
      "data" = tmp,
      "plot" = p
    )
    return(out)
  } else {
    return(tmp)
  }
  
}


#### UTILS ####

make_bedgraph = function(df, value_col) {
  data.frame(
    chrom = df$seq,
    start = df$pos - 1L,
    end   = df$pos,
    value = df[value_col],
    row.names = NULL
  )
}

rms_evaluate = function(data, known_sites, label_suffixes) {
  data$eval_df = merge(known_sites, data$cov, by=c("seq", "pos"), all.y=T)
  stopifnot(all(data$eval_df$letter.x == data$eval_df$letter.y | is.na(data$eval_df$letter.x)))
  data$eval_df = data$eval_df %>%
    mutate(letter = letter.y, .after=letter.x) %>%
    dplyr::select(-letter.x, -letter.y)
  for (sfx in label_suffixes) {
    labels = as.numeric(data$eval_df[sprintf("mod_%s", sfx)] & !is.na(data$eval_df$identity))
    data[sprintf("ROC_AUC_%s", sfx)] = mltools::auc_roc(-data$eval_df$zscore, labels)
  }
  return(data)
}