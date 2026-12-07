library(ape)
library(cluster)
library(ggplot2)

args     <- commandArgs(trailingOnly = TRUE)
fasta_in <- if (length(args) >= 1) args[1] else "data/all_sequences.fasta"
out_dir  <- if (length(args) >= 2) args[2] else "results/02_groups"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)                                    # reproducible k-means

## ---- 0. read sequences ------------------------------------------------------
fasta_in <- file.choose()
raw    <- read.dna(fasta_in, format = "fasta")  # unaligned -> a list of DNAbin
ids    <- names(raw)
outlet <- sub("_[^_]+$", "", ids)               # 'outlet_01_seq013' -> 'outlet_01'
cat(sprintf("Read %d sequences from %d outlets (length %d-%d nt)\n",
            length(raw), length(unique(outlet)),
            min(lengths(raw)), max(lengths(raw))))

## ---- 1. multiple sequence alignment (MAFFT) EMBL-EBL
----------------------------------
aln_file <- file.choose()          # pick all_sequences_aligned.fasta
aln <- read.dna(aln_file, format = "fasta")
cat("Alignment:", nrow(aln), "sequences x", ncol(aln), "columns\n")

## ---- 2. pairwise distances ------------------------------------------------------
# K80 corrects for multiple hits and for transition/transversion bias; gaps are
# ignored pairwise because the truncated reads would otherwise look 'different'.
d <- dist.dna(aln, model = "K80", pairwise.deletion = TRUE, as.matrix = TRUE)
d <- d[ids, ids]
stopifnot(all(is.finite(d)))                    # K80 can return NaN if saturated
write.csv(round(d, 5), file.path(out_dir, "distance_matrix_K80.csv"))

## ---- 3. PCoA ----------------------------------------------------------------------
pc     <- pcoa(as.dist(d))
eig    <- pc$values$Eigenvalues
pos    <- eig[eig > 1e-8]                       # keep positive eigenvalues only
pct    <- 100 * pos / sum(pos)                  # % variance per axis
coords <- pc$vectors[, seq_along(pos)]
rownames(coords) <- ids
cat("PCoA % variance, axes 1-6:", paste(round(pct[1:6], 1), collapse = " / "), "\n")

pc_df <- data.frame(id = ids, outlet = outlet,
                    PCo1 = coords[, 1], PCo2 = coords[, 2],
                    PCo3 = coords[, 3], PCo4 = coords[, 4])
axlab <- function(i) sprintf("PCo%d (%.1f%%)", i, pct[i])

## ---- 4. PCoA coloured by outlet -----------------------------------------------------
p_outlet <- ggplot(pc_df, aes(PCo1, PCo2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_colour_brewer(palette = "Dark2", name = "Food outlet") +
  labs(title = "PCoA of K80 distances - coloured by food outlet",
       x = axlab(1), y = axlab(2)) +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pcoa_by_outlet.png"), p_outlet, width = 7.5, height = 5.5, dpi = 300)

## ---- 5. k-means + silhouette ----------------------------------------------------------
# Cluster on as many PCoA axes as are needed to retain >= 90 % of the variance
n_axes <- which(cumsum(pct) >= 90)[1]
X      <- coords[, 1:n_axes, drop = FALSE]
cat("k-means uses the first", n_axes, "PCoA axes (",
    round(sum(pct[1:n_axes]), 1), "% of variance )\n")
print(p_outlet)

#
library(cluster)
set.seed(42)

ks  <- 2:10
fit <- lapply(ks, function(k) kmeans(X, centers = k, nstart = 100, iter.max = 100))
avg_sil <- sapply(fit, function(km) mean(silhouette(km$cluster, as.dist(d))[, "sil_width"]))
wss     <- sapply(fit, function(km) km$tot.withinss)
gap     <- clusGap(X, FUN = kmeans, K.max = 10, B = 200, nstart = 25)   # may take ~1 minute
k_gap   <- maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method = "Tibs2001SEmax")

k_tab <- data.frame(k = ks, avg_silhouette = round(avg_sil, 3), tot_withinss = round(wss, 2))
write.csv(k_tab, file.path(out_dir, "kmeans_k_selection.csv"), row.names = FALSE)
print(k_tab)
best_k <- ks[which.max(avg_sil)]
cat(sprintf("\nBest k by mean silhouette width: %d (%.3f);  gap-statistic k: %d\n",
            best_k, max(avg_sil), k_gap))

sel_long <- rbind(data.frame(k = ks, value = avg_sil, metric = "Mean silhouette width"),
                  data.frame(k = ks, value = wss,     metric = "Total within-cluster SS (elbow)"))
p_sel <- ggplot(sel_long, aes(k, value)) +
  geom_line() + geom_point(size = 2.5) +
  geom_vline(xintercept = best_k, linetype = 2, colour = "firebrick") +
  facet_wrap(~metric, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = ks) +
  labs(title = "Choosing the number of sequence groups", x = "Number of clusters (k)", y = NULL) +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "choose_k_silhouette_elbow.png"), p_sel, width = 9, height = 4, dpi = 300)
p_sel

km_best <- fit[[which(ks == best_k)]]
first_id <- tapply(ids, km_best$cluster, function(x) sort(x)[1])
lab      <- setNames(paste0("G", seq_along(first_id)), names(first_id)[order(first_id)])
group    <- factor(lab[as.character(km_best$cluster)], levels = paste0("G", seq_len(best_k)))
names(group) <- ids

#final groups and the second PCoA plot (coloured by group)
pc_df$group <- group[pc_df$id]
p_group <- ggplot(pc_df, aes(PCo1, PCo2, colour = group)) +
  geom_point(size = 3, alpha = 0.85) +
  stat_ellipse(level = 0.95, linewidth = 0.4, show.legend = FALSE) +
  scale_colour_brewer(palette = "Set1", name = "k-means group") +
  labs(title = sprintf("PCoA of K80 distances - coloured by k-means group (k = %d)", best_k),
       x = axlab(1), y = axlab(2)) +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pcoa_by_group.png"), p_group, width = 7.5, height = 5.5, dpi = 300)
p_group

p_group34 <- ggplot(pc_df, aes(PCo3, PCo4, colour = group)) +
  geom_point(size = 3, alpha = 0.85) + scale_colour_brewer(palette = "Set1", name = "Group") +
  labs(x = axlab(3), y = axlab(4), title = "PCoA axes 3 and 4") + theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pcoa_by_group_axes3_4.png"), p_group34, width = 7.5, height = 5.5, dpi = 300)
p_group34

#compare groups with outlet
tab <- table(Group = group, Outlet = outlet)
print(tab)
write.csv(as.data.frame.matrix(tab), file.path(out_dir, "group_by_outlet_table.csv"))
write.csv(data.frame(id = ids, outlet = outlet, group = group),
          file.path(out_dir, "sequence_groups.csv"), row.names = FALSE)

print(k_tab)                                  # silhouette and within-SS for k = 2..10
cat("best k:", best_k, " gap-statistic k:", k_gap, "\n")

grp_idx <- split(seq_along(ids), group)
within  <- sapply(grp_idx, function(i) { m <- d[i, i]; max(m[upper.tri(m)]) })
between <- sapply(seq_len(best_k), function(a) min(d[grp_idx[[a]], -grp_idx[[a]]]))
sil_final <- silhouette(as.integer(group), as.dist(d))
stats <- data.frame(group = levels(group), n = lengths(grp_idx),
                    n_outlets = sapply(grp_idx, function(i) length(unique(outlet[i]))),
                    max_within_K80 = round(within, 3),
                    min_between_K80 = round(between, 3),
                    mean_silhouette = round(tapply(sil_final[, "sil_width"], group, mean), 3))
print(stats)
write.csv(stats, file.path(out_dir, "group_summary.csv"), row.names = FALSE)

print(k_tab)                                  # silhouette and within-SS for k = 2..10
cat("best k:", best_k, " gap-statistic k:", k_gap, "\n")

grp_idx <- split(seq_along(ids), group)
within  <- sapply(grp_idx, function(i) { m <- d[i, i]; max(m[upper.tri(m)]) })
between <- sapply(seq_len(best_k), function(a) min(d[grp_idx[[a]], -grp_idx[[a]]]))
sil_final <- silhouette(as.integer(group), as.dist(d))
stats <- data.frame(group = levels(group), n = lengths(grp_idx),
                    n_outlets = sapply(grp_idx, function(i) length(unique(outlet[i]))),
                    max_within_K80 = round(within, 3),
                    min_between_K80 = round(between, 3),
                    mean_silhouette = round(tapply(sil_final[, "sil_width"], group, mean), 3))
print(stats)
write.csv(stats, file.path(out_dir, "group_summary.csv"), row.names = FALSE)

#choose one representative per group
is_complete_cds <- function(s) {
  n <- nchar(s); if (n %% 3 != 0) return(FALSE)
  cod <- substring(s, seq(1, n, 3), seq(3, n, 3))
  stops <- c("TAA", "TAG", "TGA")
  cod[1] %in% c("ATG", "GTG", "TTG") && cod[length(cod)] %in% stops &&
    !any(cod[-length(cod)] %in% stops)
}
seq_chr  <- toupper(sapply(as.character(raw), paste, collapse = ""))
complete <- sapply(seq_chr, is_complete_cds)
cat("Complete CDSs:", sum(complete), "of", length(complete), "\n")

reps <- do.call(rbind, lapply(levels(group), function(g) {
  i    <- grp_idx[[g]]
  cand <- i[complete[i]]
  if (length(cand) == 0) cand <- i
  mean_d <- sapply(cand, function(j) mean(d[j, setdiff(i, j)]))
  best   <- cand[which.min(mean_d)]
  data.frame(group = g, representative = ids[best], outlet = outlet[best],
             length_nt = nchar(seq_chr[best]), n_in_group = length(i),
             n_complete = length(cand), mean_dist_to_group = round(min(mean_d), 4))
}))
print(reps)
write.csv(reps, file.path(out_dir, "representatives.csv"), row.names = FALSE)
writeLines(as.vector(rbind(paste0(">", reps$representative), seq_chr[reps$representative])),
           file.path(out_dir, "representatives_dna.fasta"))


ks  <- 2:10
fit <- lapply(ks, function(k) kmeans(X, centers = k, nstart = 100, iter.max = 100))
avg_sil <- sapply(fit, function(km) mean(silhouette(km$cluster, as.dist(d))[, "sil_width"]))
wss     <- sapply(fit, function(km) km$tot.withinss)
gap     <- clusGap(X, FUN = kmeans, K.max = 10, B = 200, nstart = 25)
k_gap   <- maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method = "Tibs2001SEmax")

k_tab <- data.frame(k = ks, avg_silhouette = round(avg_sil, 3), tot_withinss = round(wss, 2))
write.csv(k_tab, file.path(out_dir, "kmeans_k_selection.csv"), row.names = FALSE)
print(k_tab)
best_k <- ks[which.max(avg_sil)]
cat(sprintf("\nBest k by mean silhouette width: %d (%.3f);  gap-statistic k: %d\n",
            best_k, max(avg_sil), k_gap))

sel_long <- rbind(data.frame(k = ks, value = avg_sil, metric = "Mean silhouette width"),
                  data.frame(k = ks, value = wss,     metric = "Total within-cluster SS (elbow)"))
p_sel <- ggplot(sel_long, aes(k, value)) +
  geom_line() + geom_point(size = 2.5) +
  geom_vline(xintercept = best_k, linetype = 2, colour = "firebrick") +
  facet_wrap(~metric, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = ks) +
  labs(title = "Choosing the number of sequence groups", x = "Number of clusters (k)", y = NULL) +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "choose_k_silhouette_elbow.png"), p_sel, width = 9, height = 4, dpi = 300)

## final clustering -------------------------------------------------------------------------
km_best <- fit[[which(ks == best_k)]]
# Stable, reproducible labels: G1 = the cluster that contains the alphabetically
# first sequence ID, G2 = the next, ... (k-means' own 1..k labels are arbitrary)
first_id <- tapply(ids, km_best$cluster, function(x) sort(x)[1])
lab      <- setNames(paste0("G", seq_along(first_id)), names(first_id)[order(first_id)])
group    <- factor(lab[as.character(km_best$cluster)], levels = paste0("G", seq_len(best_k)))
names(group) <- ids

sil_final <- silhouette(as.integer(group), as.dist(d))
sil_df <- data.frame(id = ids, group = group, outlet = outlet, sil_width = sil_final[, "sil_width"])
sil_df <- sil_df[order(sil_df$group, -sil_df$sil_width), ]
sil_df$id <- factor(sil_df$id, levels = sil_df$id)
p_sil <- ggplot(sil_df, aes(id, sil_width, fill = group)) +
  geom_col(width = 1) + scale_fill_brewer(palette = "Set1", name = "Group") +
  labs(title = sprintf("Silhouette widths, k = %d (mean = %.3f)", best_k, mean(sil_df$sil_width)),
       x = "Sequences (ordered by group)", y = "Silhouette width") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(out_dir, "silhouette_per_sequence.png"), p_sil, width = 9, height = 4, dpi = 300)

## ---- 6. PCoA coloured by inferred group -------------------------------------------------
pc_df$group <- group[pc_df$id]
p_group <- ggplot(pc_df, aes(PCo1, PCo2, colour = group)) +
  geom_point(size = 3, alpha = 0.85) +
  stat_ellipse(level = 0.95, linewidth = 0.4, show.legend = FALSE) +
  scale_colour_brewer(palette = "Set1", name = "k-means group") +
  labs(title = sprintf("PCoA of K80 distances - coloured by k-means group (k = %d)", best_k),
       x = axlab(1), y = axlab(2)) +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pcoa_by_group.png"), p_group, width = 7.5, height = 5.5, dpi = 300)

p_group34 <- ggplot(pc_df, aes(PCo3, PCo4, colour = group)) +    # extra view of axes 3-4
  geom_point(size = 3, alpha = 0.85) + scale_colour_brewer(palette = "Set1", name = "Group") +
  labs(x = axlab(3), y = axlab(4), title = "PCoA axes 3 and 4") + theme_bw(base_size = 12)
ggsave(file.path(out_dir, "pcoa_by_group_axes3_4.png"), p_group34, width = 7.5, height = 5.5, dpi = 300)

## ---- 7. group x outlet --------------------------------------------------------------------
tab <- table(Group = group, Outlet = outlet)
print(tab)
write.csv(as.data.frame.matrix(tab), file.path(out_dir, "group_by_outlet_table.csv"))
tab_df <- as.data.frame(tab)
p_tab <- ggplot(tab_df, aes(Outlet, Group, fill = Freq)) +
  geom_tile(colour = "white") + geom_text(aes(label = ifelse(Freq > 0, Freq, ""))) +
  scale_fill_gradient(low = "white", high = "steelblue", name = "n seqs") +
  labs(title = "Distribution of sequence groups across food outlets") + theme_bw(base_size = 12)
ggsave(file.path(out_dir, "group_by_outlet_heatmap.png"), p_tab, width = 8, height = 4, dpi = 300)

# supporting numbers for the justification of k
grp_idx <- split(seq_along(ids), group)
within  <- sapply(grp_idx, function(i) { m <- d[i, i]; max(m[upper.tri(m)]) })
between <- sapply(seq_len(best_k), function(a) min(d[grp_idx[[a]], -grp_idx[[a]]]))
stats <- data.frame(group = levels(group), n = lengths(grp_idx),
                    n_outlets = sapply(grp_idx, function(i) length(unique(outlet[i]))),
                    max_within_K80 = round(within, 3), min_between_K80 = round(between, 3),
                    
                    mean_silhouette = round(tapply(sil_df$sil_width, sil_df$group, mean), 3))
print(stats)
write.csv(stats, file.path(out_dir, "group_summary.csv"), row.names = FALSE)
write.csv(data.frame(id = ids, outlet = outlet, group = group),
          file.path(out_dir, "sequence_groups.csv"), row.names = FALSE)

## ---- STEP 3: representative sequence per group -------------------------------------------
# Rule: among the sequences that are COMPLETE coding sequences (length multiple of
# 3, starts with ATG/GTG/TTG, ends with a stop, no internal stop) choose the
# MEDOID = the sequence with the smallest mean distance to all other members of its
# group. The medoid is the most 'central' real sequence, i.e. least affected by
# sequencing noise or lineage-specific variation, and being complete it gives an
# unambiguous full-length ORF for translation.
is_complete_cds <- function(s) {
  n <- nchar(s); if (n %% 3 != 0) return(FALSE)
  cod <- substring(s, seq(1, n, 3), seq(3, n, 3))
  stops <- c("TAA", "TAG", "TGA")
  cod[1] %in% c("ATG", "GTG", "TTG") && cod[length(cod)] %in% stops &&
    !any(cod[-length(cod)] %in% stops)
}
# as.character() must be applied to the WHOLE DNAbin list (elements lose their
# class inside sapply and would be returned as hex bytes)
seq_chr  <- toupper(sapply(as.character(raw), paste, collapse = ""))
complete <- sapply(seq_chr, is_complete_cds)
cat("\nComplete CDSs:", sum(complete), "of", length(complete), "\n")

reps <- do.call(rbind, lapply(levels(group), function(g) {
  i    <- grp_idx[[g]]
  cand <- i[complete[i]]
  if (length(cand) == 0) cand <- i
  mean_d <- sapply(cand, function(j) mean(d[j, setdiff(i, j)]))
  best   <- cand[which.min(mean_d)]
  data.frame(group = g, representative = ids[best], outlet = outlet[best],
             length_nt = nchar(seq_chr[best]), n_in_group = length(i),
             n_complete = length(cand), mean_dist_to_group = round(min(mean_d), 4))
}))
print(reps)
write.csv(reps, file.path(out_dir, "representatives.csv"), row.names = FALSE)
writeLines(as.vector(rbind(paste0(">", reps$representative), seq_chr[reps$representative])),
           file.path(out_dir, "representatives_dna.fasta"))   # upper-case, one line per sequence
sink(file.path(out_dir, "sessionInfo_R.txt")); print(sessionInfo()); sink()
cat("\nDone. Outputs in", out_dir, "\n")

#Check alignment quality in RStudio

library(Biostrings)

alignment <- readAAStringSet(file.choose())
length(alignment)
width(alignment)

unique(width(alignment))

alignment_matrix <- as.matrix(alignment)

#Check percentage of gap
gap_percentage <- colMeans(
  alignment_matrix == "-"
) * 100

summary(gap_percentage)

#Plot the gap distribution
plot(
  gap_percentage,
  type = "l",
  col = "blue",
  xlab = "Alignment position",
  ylab = "Gap percentage (%)",
  main = "Gap distribution across RpoB protein alignment"
)

abline(h = 30, col = "red", lty = 2)

sum(gap_percentage > 30)

#Identify positions to retain
keep_positions <- gap_percentage <= 30

sum(keep_positions)

#Remove highly gapped
filtered_matrix <- alignment_matrix[
  , keep_positions,
  drop = FALSE
]
dim(filtered_matrix)

#Convert the matrix back into protein sequences
filtered_alignment <- AAStringSet(
  apply(filtered_matrix, 1, paste0, collapse = "")
)

names(filtered_alignment) <- names(alignment)

writeXStringSet(
  filtered_alignment,
  "results/07_alignment/filtered_rpoB_proteins.fasta"
)

length(filtered_alignment)

unique(width(filtered_alignment))

names(filtered_alignment)