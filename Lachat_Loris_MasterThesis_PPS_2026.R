##### ================================================================= #####
#####   ANALYSE DES RELEVÉS DE VÉGÉTATION ET ANALYSES DE SOL - PPS      #####
#####   TRAVAIL DE MASTER - LORIS LACHAT                                #####
#####   Université de Neuchâtel | 2025-2026                             #####
#####   Version 10.1 - novembre 2026 (archive GitHub, décembre 2026)    #####
##### ================================================================= #####

# Structure du script :
#   0. Paramètres et packages
#   1. Chargement des données et construction des matrices
#   2. Espèces communes et non communes
#   3. Richesse spécifique et proportion d'espèces OEA
#   4. Bêta-diversité
#   5. Sol
#   6. Valeurs indicatrices de Landolt (CWM)
#   7. Espèces indicatrices (IndVal)
#   8. RDA : composition 2025 ~ sol
#   9. Trajectoires selon l'utilisation (H3)
#  10. Export de la liste d'espèces
#  11. Contrôles et analyses de sensibilité
#  12. Versions des logiciels
#  13. Résumé des résultats (fichier texte)
#  14. Session R (packages et versions)
#
# Version archivée : identique au script de l'Annexe G pour les analyses.
# Seules diffèrent la lecture des données (CSV du dossier data/, voir
# data/dictionnaire_colonnes.csv), les chemins relatifs (figures/ et
# resultats/) et la section 14.


# ======================================================================
# 0. PARAMÈTRES ET PACKAGES
# ======================================================================

# Chemins relatifs : lancer le script depuis la racine du dépôt
dossier_donnees   <- "data"
dossier_figures   <- "figures"
dossier_resultats <- "resultats"
dir.create(dossier_figures,   showWarnings = FALSE)
dir.create(dossier_resultats, showWarnings = FALSE)

# Sensibilité : TRUE pour garder Festuca (voir 1.7)
garder_festuca <- FALSE

# Sensibilité : FALSE pour garder Rhinanthus et Sedum tels que notés
# sur le terrain (voir 1.4)
regrouper_incertains <- TRUE

# Utilisation des sites (voir 1.11 et 9) : "2004" pour les fiches
# des objets partiels (analyse principale), "2025" pour l'utilisation
# observée sur le terrain
annee_utilisation <- "2004"
col_util <- paste0("utilisation_", annee_utilisation)

library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(ggplot2)
library(ggrepel)
library(corrplot)
library(indicspecies)
library(betapart)
library(writexl)
library(svglite)

# Couleurs utilisées dans plusieurs figures
cols_yr    <- c("2000" = "#7F3C8D", "2025" = "#11A579")
cols_trend <- c("Baisse" = "#E63946", "Hausse" = "#2A9D8F", "Stable" = "#F4A261")

# Lecture d'un CSV du dossier data/ : les colonnes reprennent leur nom et
# leur type d'origine (Excel) d'après data/dictionnaire_colonnes.csv
dictionnaire <- read.csv(file.path(dossier_donnees, "dictionnaire_colonnes.csv"),
                         colClasses = "character", na.strings = character(0),
                         fileEncoding = "UTF-8")

lire_csv <- function(fichier) {
  dico <- dictionnaire[dictionnaire$fichier == fichier, ]
  types <- c(numeric = "numeric", character = "character", logical = "logical",
             POSIXct = "character")[dico$classe]
  df <- read.csv(file.path(dossier_donnees, fichier), colClasses = unname(types),
                 na.strings = "", fileEncoding = "UTF-8",
                 stringsAsFactors = FALSE, check.names = FALSE)
  for (j in which(dico$classe == "POSIXct"))
    df[[j]] <- as.POSIXct(df[[j]], tz = "UTC")
  names(df) <- dico$colonne_originale[match(names(df), dico$colonne_csv)]
  tibble::as_tibble(df)
}

# Nom de site à partir du numéro de relevé
nom_site <- function(releve) noms_sites$Nom_releve[match(releve, noms_sites$releve)]

# Étoiles de significativité
etoiles <- function(p) {
  if (is.na(p))  return("")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  if (p < 0.1)   return(".")
  ""
}


# ======================================================================
# 1. CHARGEMENT DES DONNÉES ET CONSTRUCTION DES MATRICES
# ======================================================================

# --- 1.1 Noms de sites ------------------------------------------------
noms_sites <- lire_csv("noms_sites.csv")
noms_sites <- noms_sites[1:40, 1:2]
colnames(noms_sites) <- c("releve", "Nom_releve")


# --- 1.2 Braun-Blanquet -> % de recouvrement ---------------------------
# Point médian de chaque classe. Les classes 2a et 2b de 2025 sont
# ramenées à la classe 2, seule utilisée en 2000.
convert_BB <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("2a", "2b")] <- "2"
  valeurs <- c("r" = 0.05, "+" = 0.55, "1" = 3.0, "2" = 15.0,
               "3" = 37.5, "4" = 62.5, "5" = 87.5)
  unname(valeurs[x])
}


# --- 1.3 Nettoyage des noms d'espèces ---------------------------------
# Minuscules, sans cf./subsp./var./aggr., genre + épithète.
# Le marqueur /tax1, /tax2 est conservé ("ranunculus sp tax2").
clean_species_name <- function(x) {
  x   <- tolower(trimws(x))
  tax <- str_extract(x, "/tax\\d+")
  x   <- gsub("/tax\\d+", "", x)
  x <- gsub("\\bcf\\.\\s*", "", x)
  x <- gsub("\\(.*?\\)", "", x)
  x <- gsub("subsp\\..*", "", x)
  x <- gsub("var\\..*", "", x)
  x <- gsub("\\s+agg\\..*|\\s+aggr\\..*", "", x)
  x <- sapply(strsplit(trimws(x), "\\s+"),
              function(y) paste(y[1:min(2, length(y))], collapse = " "))
  x <- gsub("[[:punct:]]", "", x)
  x <- trimws(gsub("\\s+", " ", x))
  ifelse(is.na(tax), x, paste(x, sub("/", "", tax)))
}

# Ajoute " sp" aux genres seuls (pas aux familles en -aceae)
add_sp_to_genus <- function(x) {
  x <- trimws(x)
  seul <- !grepl("\\s", x) & !grepl("aceae$", x)
  x[seul] <- paste0(x[seul], " sp")
  x
}

# TRUE si le taxon est un genre ("carex sp", "ranunculus sp tax2")
est_genre <- function(x) grepl("^\\S+ sp( tax\\d+)?$", x)


# --- 1.4 Harmonisation des agrégats -----------------------------------
#   - Trifolium repens/thalii -> T. repens (thalii est alpin, sites < 1150 m)
#   - Ononis : tout rattaché à l'agrégat, nommé "Ononis repens"
#   - Poa pratensis/trivialis -> P. pratensis
#   - Asperula : gardé au genre
#   - Galium album et G. mollugo : agrégat G. mollugo
#   - Rhinanthus, Sedum acre/sexangulare : regroupés (déterminations
#     incertaines), sauf si regrouper_incertains = FALSE
harmoniser_taxons <- function(df, col_orig = NULL) {
  orig <- if (!is.null(col_orig)) df[[col_orig]] else rep("", nrow(df))
  df %>% mutate(especes = case_when(
    grepl("repens/thalii", orig)        ~ "Trifolium repens",
    grepl("repens/spinosa", orig)       ~ "Ononis repens",
    grepl("pratensis/trivialis", orig)  ~ "Poa pratensis",
    grepl("^Asperula", orig)            ~ "Asperula indet",
    grepl("^Ononis", especes)           ~ "Ononis repens",
    grepl("^Asperula", especes)         ~ "Asperula indet",
    grepl("^Poa pratensis", especes)    ~ "Poa pratensis",
    grepl("^Galium (album|mollugo)", especes)  ~ "Galium mollugo aggr.",
    regrouper_incertains & grepl("^Rhinanthus", especes)               ~ "Rhinanthus indet",
    regrouper_incertains & grepl("^Sedum (acre|sexangulare)", especes) ~ "Sedum indet",
    TRUE ~ especes
  ))
}


# --- 1.5 Données 2025 -------------------------------------------------
# Les espèces notées hors de la placette (Soubey) sont retirées.
df2025 <- lire_csv("releves_2025.csv") %>%
  filter(!remarque %in% "En dehors de la parcelle")

# Recouvrements manquants :
#   R1_rohrberg : Anthericum et Anacamptis, recouvrement oublié -> "+"
#   R2_soubey   : Dactylis et Cynosurus, présence douteuse -> exclues,
#                 mais gardées ("+") dans df2025_sens (section 11.2)
df2025$recouvrement[df2025$nom_releve == "R1_rohrberg" & is.na(df2025$recouvrement)] <- "+"

df2025_sens <- df2025
df2025_sens$recouvrement[is.na(df2025_sens$recouvrement)] <- "+"

df2025 <- filter(df2025, !is.na(recouvrement))

preparer_2025 <- function(df) {
  df %>%
    harmoniser_taxons() %>%
    mutate(taxon   = add_sp_to_genus(clean_species_name(especes)),
           pct     = convert_BB(recouvrement),
           oea_sec = OEA_prairies_seches %in% "oui") %>%
    select(releve, especes_terrain, taxon, pct, oea_sec)
}

long2025      <- preparer_2025(df2025)
long2025_sens <- preparer_2025(df2025_sens)


# --- 1.6 Données OFEV 2000 --------------------------------------------
# Seules les observations ponctuelles (xy_type = "C") correspondent aux
# placettes. Les observations douteuses (doubt_status = 2) sont ramenées
# au genre, comme les "cf." de 2025.
df2000 <- lire_csv("releves_2000_ofev.csv") %>%
  filter(xy_type == "C") %>%
  mutate(especes = ifelse(doubt_status %in% 2,
                          paste(word(especes, 1), "sp."), especes))

long2000 <- df2000 %>%
  harmoniser_taxons("original_taxon") %>%
  mutate(taxon   = add_sp_to_genus(clean_species_name(especes)),
         taxon   = ifelse(taxon == "thymus serpyllum", "thymus pulegioides", taxon),
         pct     = convert_BB(recouvrement),
         oea_sec = OEA_prairies_seches %in% "oui") %>%
  select(releve, original_taxon, taxon, pct, oea_sec)

# Une classe de recouvrement inconnue donnerait NA : on s'arrête
stopifnot(!any(is.na(long2025$pct)), !any(is.na(long2025_sens$pct)),
          !any(is.na(long2000$pct)))


# --- 1.7 Taxons retirés -----------------------------------------------
# Familles non identifiées : retirées.
# Festuca : retiré aux deux périodes, car les fétuques n'ont pas été
# reconnues en 2025 avant le 10 juillet (aucune dans les relevés du
# 5 juin au 9 juillet).
retirer <- function(l) filter(l, !grepl("aceae$", taxon),
                              garder_festuca | !grepl("^festuca", taxon))

long2025      <- retirer(long2025)
long2025_sens <- retirer(long2025_sens)
long2000      <- retirer(long2000)

liste2000 <- long2000   # pour l'export de la section 10


# --- 1.8 Symétrie au genre --------------------------------------------
# Si un taxon n'est noté qu'au genre sur une placette, les espèces de ce
# genre notées à l'autre période (et absentes de la première) sont
# ramenées au genre. Sinon le même taxon compterait comme une perte et un
# gain. Appliqué dans les deux sens, à partir des tableaux d'origine.
ramener_au_genre <- function(l, l_autre, periode) {
  genres <- l_autre %>%
    filter(est_genre(taxon)) %>%
    mutate(genre = word(taxon, 1)) %>%
    group_by(releve, genre) %>%
    summarise(nom_genre = first(taxon), .groups = "drop")
  deja <- paste(l_autre$releve, l_autre$taxon)
  l %>%
    mutate(genre = word(taxon, 1)) %>%
    left_join(genres, by = c("releve", "genre")) %>%
    mutate(ramener = !is.na(nom_genre) & !est_genre(taxon) &
                     !paste(releve, taxon) %in% deja,
           taxon_avant = taxon,
           taxon = ifelse(ramener, nom_genre, taxon),
           Periode = periode) %>%
    select(-genre, -nom_genre)
}

long2000_orig <- long2000
long2025_orig <- long2025

long2000      <- ramener_au_genre(long2000,      long2025_orig, "2000")
long2025      <- ramener_au_genre(long2025,      long2000_orig, "2025")
long2025_sens <- ramener_au_genre(long2025_sens, long2000_orig, "2025")

cas_genre <- bind_rows(filter(long2000, ramener), filter(long2025, ramener)) %>%
  mutate(Site = nom_site(releve)) %>%
  select(Periode, Site, Nom_avant = taxon_avant, Nom_apres = taxon) %>%
  arrange(Site, Periode)

cat("\nTaxons ramenés au genre (symétrie) :\n")
print(as.data.frame(cas_genre), row.names = FALSE)


# --- 1.9 Statut OEA ---------------------------------------------------
# Espèces OEA des prairies et pâturages secs (liste 2015). Un taxon OEA
# dans l'un des deux fichiers l'est aux deux (Ononis et Thymus sont notés
# en agrégat en 2000). Les genres n'ont pas de statut.
oea_taxons <- bind_rows(select(long2000, taxon, oea_sec),
                        select(long2025, taxon, oea_sec)) %>%
  filter(!est_genre(taxon)) %>%
  group_by(taxon) %>%
  summarise(oea_sec = any(oea_sec), .groups = "drop")

taxons_oea <- oea_taxons$taxon[oea_taxons$oea_sec]
cat("\nTaxons OEA des prairies sèches :", length(taxons_oea), "\n")


# --- 1.10 Matrices sites x espèces ------------------------------------
# Un taxon présent sur plusieurs lignes d'une placette : recouvrements
# additionnés, plafonnés à 100 %.
vers_matrice <- function(l) {
  m <- l %>%
    group_by(releve, taxon) %>%
    summarise(pct = min(sum(pct), 100), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = pct, values_fill = 0) %>%
    arrange(releve) %>%
    as.data.frame()
  rownames(m) <- nom_site(m$releve)
  m$releve <- NULL
  m <- m[, sort(colnames(m)), drop = FALSE]
  m[, colSums(m) > 0, drop = FALSE]
}

mat2025      <- vers_matrice(long2025)
mat2025_sens <- vers_matrice(long2025_sens)
mat2000      <- vers_matrice(long2000)

# Les tests appariés supposent le même ordre de sites
stopifnot(identical(rownames(mat2000), rownames(mat2025)))

cat("mat2000 :", nrow(mat2000), "relevés x", ncol(mat2000), "taxons\n")
cat("mat2025 :", nrow(mat2025), "relevés x", ncol(mat2025), "taxons\n")


# --- 1.11 Objet PPS et utilisation de chaque site ---------------------
objets <- df2025 %>%
  distinct(releve, objet) %>%
  mutate(Site = nom_site(releve))

# Utilisation de chaque site, selon l'interrupteur annee_utilisation :
#   "2004" : fiches des objets partiels (juillet 2004), codes I (prairie,
#            y compris pâturage fauché), E (pâturage) et B (friche)
#   "2025" : utilisation observée sur le terrain en 2025
utilisation <- df2025 %>%
  distinct(releve, util_brute = .data[[col_util]]) %>%
  mutate(Site = nom_site(releve),
         Utilisation = case_when(grepl("^Friche", util_brute) ~ "Friche",
                                 grepl("^Pr", util_brute)     ~ "Prairie",
                                 grepl("^P", util_brute)      ~ "Pâturage"))

# Une placette avec deux utilisations ou une valeur non reconnue : on s'arrête
stopifnot(nrow(utilisation) == 40, !any(is.na(utilisation$Utilisation)))


# ======================================================================
# 2. ESPÈCES COMMUNES ET NON COMMUNES
# ======================================================================

sp2000   <- colnames(mat2000)
sp2025   <- colnames(mat2025)
communes <- intersect(sp2000, sp2025)
only2000 <- setdiff(sp2000, communes)
only2025 <- setdiff(sp2025, communes)

cat("\nTaxons 2000 :", length(sp2000))
cat("\nTaxons 2025 :", length(sp2025))
cat("\nCommuns :", length(communes))
cat("\nUniquement 2000 :", length(only2000))
cat("\nUniquement 2025 :", length(only2025), "\n")

# Taxons communs seulement (NMDS, PERMANOVA, betadisper, turnover)
mat2000_comm <- mat2000[, communes, drop = FALSE]
mat2025_comm <- mat2025[, communes, drop = FALSE]


# ======================================================================
# 3. RICHESSE SPÉCIFIQUE ET PROPORTION D'ESPÈCES OEA
# ======================================================================

rs_2000 <- as.numeric(specnumber(mat2000))
rs_2025 <- as.numeric(specnumber(mat2025))

richesse_df <- data.frame(
  Site          = rownames(mat2025),
  Richesse_2000 = rs_2000,
  Richesse_2025 = rs_2025,
  Delta         = rs_2025 - rs_2000
) %>%
  mutate(Trend = case_when(Delta < 0 ~ "Baisse",
                           Delta > 0 ~ "Hausse",
                           TRUE      ~ "Stable"))

cat("\nRichesse moyenne 2000 :", round(mean(rs_2000), 2), "±", round(sd(rs_2000), 2), "\n")
cat("Richesse moyenne 2025 :", round(mean(rs_2025), 2), "±", round(sd(rs_2025), 2), "\n")


# --- 3.1 Wilcoxon apparié ---------------------------------------------
w_test <- wilcox.test(richesse_df$Richesse_2025, richesse_df$Richesse_2000,
                      paired = TRUE, exact = FALSE)
delta_med <- median(richesse_df$Delta)

cat(sprintf("\nWilcoxon apparié : V = %.0f, p = %.2e\n", w_test$statistic, w_test$p.value))
cat(sprintf("Δ médian = %g | Baisse : %d | Hausse : %d | Stable : %d\n",
            delta_med, sum(richesse_df$Delta < 0), sum(richesse_df$Delta > 0),
            sum(richesse_df$Delta == 0)))


# --- 3.2 Richesse 2000 corrigée pour la surface -----------------------
# 2000 : cercle de 3 m de rayon (28,3 m²) ; 2025 : 10 m².
# S10 = S28,3 x (10 / 28,3)^z, z de Dembicz et al. (2021),
# Festuco-Brometea, plantes vasculaires.
aire_2000 <- pi * 3^2
aire_2025 <- 10
z <- 0.264
z_sensib <- c(q10 = 0.186, S = 0.240, log_S = 0.264, q90 = 0.353)

richesse_corr <- data.frame()
for (nom in names(z_sensib)) {
  facteur <- (aire_2025 / aire_2000)^z_sensib[[nom]]
  s2000c  <- richesse_df$Richesse_2000 * facteur
  d       <- richesse_df$Richesse_2025 - s2000c
  w       <- wilcox.test(richesse_df$Richesse_2025, s2000c, paired = TRUE, exact = FALSE)
  richesse_corr <- rbind(richesse_corr, data.frame(
    Variante = nom, z = z_sensib[[nom]], Facteur = facteur,
    Moy_2000_corr = mean(s2000c), Delta_median = median(d),
    n_baisse = sum(d < 0), n_hausse = sum(d > 0),
    V = unname(w$statistic), p_value = w$p.value))
}

richesse_df$Richesse_2000_corr <- richesse_df$Richesse_2000 * (aire_2025 / aire_2000)^z
richesse_df$Delta_corr <- richesse_df$Richesse_2025 - richesse_df$Richesse_2000_corr

cat("\nRichesse 2000 corrigée pour la surface :\n")
print(richesse_corr, digits = 3, row.names = FALSE)


# --- 3.3 Proportion d'espèces OEA -------------------------------------
# Part des taxons déterminés à l'espèce qui sont des espèces OEA.
prop_oea <- function(mat) {
  esp <- !est_genre(colnames(mat))
  oea <- esp & colnames(mat) %in% taxons_oea
  as.numeric(rowSums(mat[, oea] > 0) / rowSums(mat[, esp] > 0))
}

richesse_df$OEA_2000  <- prop_oea(mat2000)
richesse_df$OEA_2025  <- prop_oea(mat2025)
richesse_df$Delta_OEA <- richesse_df$OEA_2025 - richesse_df$OEA_2000

w_oea <- wilcox.test(richesse_df$OEA_2025, richesse_df$OEA_2000,
                     paired = TRUE, exact = FALSE)

cat(sprintf("\nProportion OEA 2000 : %.3f ± %.3f\n",
            mean(richesse_df$OEA_2000), sd(richesse_df$OEA_2000)))
cat(sprintf("Proportion OEA 2025 : %.3f ± %.3f\n",
            mean(richesse_df$OEA_2025), sd(richesse_df$OEA_2025)))
cat(sprintf("Wilcoxon apparié : V = %.0f, p = %.2e | Δ médian = %+.3f\n",
            w_oea$statistic, w_oea$p.value, median(richesse_df$Delta_OEA)))


# --- 3.4 Figure 4 : richesse 2000 vs 2025 -----------------------------
ggplot(richesse_df, aes(x = Richesse_2000, y = Richesse_2025)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "red", linewidth = 0.7) +
  geom_abline(slope = 1, intercept = delta_med,
              linetype = "dotted", color = "coral", linewidth = 0.7) +
  geom_point(aes(color = Trend), size = 2) +
  annotate("text", x = 7, y = 10, label = "Équilibre (Δ = 0)",
           color = "red", size = 3, hjust = 0, fontface = "italic", angle = 45) +
  annotate("text", x = 11, y = 2,
           label = sprintf("Tendance médiane (Δ = %g)", delta_med),
           color = "coral", size = 3, hjust = 0, fontface = "italic", angle = 45) +
  scale_color_manual(values = cols_trend) +
  coord_fixed(xlim = c(0, 65), ylim = c(0, 65)) +
  labs(title = "Richesse spécifique : 2000 vs 2025",
       x     = "Richesse spécifique (2000, 28,3 m²)",
       y     = "Richesse spécifique (2025, 10 m²)",
       color = "Tendance") +
  theme_minimal(base_size = 10) +
  theme(plot.title      = element_text(face = "bold", size = 12),
        axis.title.x    = element_text(margin = margin(t = 10)),
        axis.title.y    = element_text(margin = margin(r = 10)),
        legend.position = "top")

ggsave("Figure4_RS_scatter.png", path = dossier_figures,
       width = 15, height = 15, units = "cm", dpi = 300)


# --- 3.5 Figure F.1 : richesse par site (dumbbell) --------------------
richesse_plot <- richesse_df %>%
  arrange(Delta) %>%
  mutate(Arrow    = ifelse(Delta < 0, "↓", ifelse(Delta > 0, "↑", "→")),
         Site_lab = factor(paste0(Site, " ", Arrow),
                           levels = paste0(Site, " ", Arrow)))

yline <- sum(richesse_plot$Delta < 0) + 0.5

ggplot(richesse_plot, aes(y = Site_lab)) +
  geom_vline(xintercept = seq(0, 60, 10), color = "grey85", linewidth = 0.4) +
  geom_segment(aes(x = Richesse_2000, xend = Richesse_2025, yend = Site_lab),
               color = "grey60", linewidth = 0.8) +
  # geom_hline après une couche discrète, sinon l'axe y devient continu
  geom_hline(yintercept = yline, color = "red3", linewidth = 0.5, linetype = "dashed") +
  geom_point(aes(x = Richesse_2000, color = "2000"), size = 3.5) +
  geom_point(aes(x = Richesse_2025, color = "2025"), size = 3.5) +
  geom_text(aes(x = 62, label = ifelse(Delta > 0, paste0("+", Delta), Delta)),
            size = 3, hjust = 0,
            color = ifelse(richesse_plot$Delta < 0, "#E63946", "#2A9D8F")) +
  scale_color_manual(values = cols_yr, name = "Année") +
  scale_x_continuous(breaks = seq(0, 60, 10), limits = c(0, 67)) +
  labs(title = "Richesse spécifique par site (2000 vs 2025)",
       x = "Richesse spécifique", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(
          size = 10, face = "bold",
          color = ifelse(richesse_plot$Delta < 0, "#E63946", "#2A9D8F")),
        plot.title      = element_text(size = 16, face = "bold"),
        axis.title.x    = element_text(face = "bold", size = 13, margin = margin(t = 10)),
        legend.position = "top",
        legend.text     = element_text(face = "bold"),
        panel.grid      = element_blank())

ggsave("FigureF1_RS_dumbbell.svg", path = dossier_figures,
       width = 20, height = 24, units = "cm", bg = "white")


# --- 3.6 Figure 5 : Δ brut et Δ corrigé par site ---------------------
richesse_corr_wide <- richesse_df %>%
  select(Site, Delta, Delta_corr) %>%
  arrange(Delta_corr) %>%
  mutate(Arrow    = ifelse(Delta_corr < 0, "↓", "↑"),
         Site_lab = factor(paste0(Site, " ", Arrow),
                           levels = paste0(Site, " ", Arrow)))

couleurs_lab <- ifelse(richesse_corr_wide$Delta_corr < 0, "#E63946", "#2A9D8F")
yline_corr   <- sum(richesse_corr_wide$Delta_corr < 0) + 0.5

richesse_corr_plot <- richesse_corr_wide %>%
  pivot_longer(c(Delta, Delta_corr), names_to = "Version", values_to = "Valeur") %>%
  mutate(Couleur = case_when(Version == "Delta" ~ "Brut",
                             Valeur < 0         ~ "Corrigé* : baisse",
                             TRUE               ~ "Corrigé* : hausse"))

ggplot(richesse_corr_plot, aes(x = Valeur, y = Site_lab)) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_line(aes(group = Site_lab), color = "grey85") +
  geom_hline(yintercept = yline_corr, color = "red3",
             linewidth = 0.5, linetype = "dashed") +
  geom_point(aes(color = Couleur), size = 2.8) +
  scale_color_manual(values = c("Brut"              = "grey65",
                                "Corrigé* : baisse" = "#E63946",
                                "Corrigé* : hausse" = "#2A9D8F")) +
  labs(title   = "Variation de richesse par site (2025 − 2000)",
       x = "Δ richesse spécifique", y = NULL, color = NULL,
       caption = sprintf("* Richesse de 2000 ramenée à 10 m² avec z = %s.",
                         format(z, decimal.mark = ","))) +
  theme_minimal(base_size = 12) +
  theme(plot.title      = element_text(face = "bold", size = 15),
        axis.text.y     = element_text(size = 10, face = "bold", color = couleurs_lab),
        plot.caption    = element_text(size = 10, face = "italic", margin = margin(t = 15)),
        legend.position = "top")

ggsave("Figure5_RS_delta_corrige.png", path = dossier_figures,
       width = 20, height = 22, units = "cm", dpi = 300)


# ======================================================================
# 4. BÊTA-DIVERSITÉ
# ======================================================================

# --- 4.1 Matrice commune aux deux périodes ----------------------------
sites   <- rownames(mat2025_comm)
mat_all <- rbind(mat2000_comm, mat2025_comm)
rownames(mat_all) <- c(paste0(sites, "_2000"), paste0(sites, "_2025"))

meta <- data.frame(
  Site  = factor(rep(sites, times = 2), levels = sites),
  Annee = factor(rep(c("2000", "2025"), each = length(sites)),
                 levels = c("2000", "2025"))
)

dist_bray <- vegdist(mat_all, method = "bray")
dist_jacc <- vegdist(mat_all, method = "jaccard", binary = TRUE)


# --- 4.2 PERMANOVA appariée -------------------------------------------
# Permutations à l'intérieur de chaque site. Jaccard en complément, car
# il ne dépend pas de la conversion des recouvrements.
perm <- how(nperm = 999)
setBlocks(perm) <- meta$Site

set.seed(42)
perma <- adonis2(dist_bray ~ Annee, data = meta, permutations = perm)
set.seed(42)
perma_jacc <- adonis2(dist_jacc ~ Annee, data = meta, permutations = perm)

cat("\nPERMANOVA, Bray-Curtis :\n"); print(perma)
cat("\nPERMANOVA, Jaccard :\n");     print(perma_jacc)


# --- 4.3 Dispersion (betadisper) --------------------------------------
# Vérifie que la PERMANOVA reflète un déplacement de la composition et
# pas une différence de dispersion.
bd <- betadisper(dist_bray, group = meta$Annee)
set.seed(42)
bd_test <- permutest(bd, permutations = 999)
print(bd_test)

bd_jacc <- betadisper(dist_jacc, group = meta$Annee)
set.seed(42)
bd_test_jacc <- permutest(bd_jacc, permutations = 999)
print(bd_test_jacc)


# --- 4.4 NMDS (k = 3), Figure 6 ---------------------------------------
set.seed(42)
nmds3 <- metaMDS(mat_all, distance = "bray", k = 3,
                 trymax = 300, autotransform = FALSE, trace = FALSE)
cat(sprintf("\nNMDS stress (k = 3) : %.4f\n", nmds3$stress))

coords3 <- scores(nmds3, display = "sites")
df_nmds <- data.frame(NMDS1 = coords3[, 1], NMDS2 = coords3[, 2], meta)

ggplot(df_nmds, aes(x = NMDS1, y = NMDS2, color = Annee, shape = Annee)) +
  stat_ellipse(aes(fill = Annee), geom = "polygon", alpha = 0.15, level = 0.95) +
  geom_point(size = 2.8) +
  scale_color_manual(values = cols_yr) +
  scale_fill_manual(values  = cols_yr) +
  scale_shape_manual(values = c("2000" = 16, "2025" = 17)) +
  coord_equal() +
  labs(title    = "NMDS : composition floristique des PPS du Jura",
       subtitle = "Distance de Bray-Curtis, ellipses à 95 % des relevés",
       x = "NMDS1", y = "NMDS2",
       color = "Année", fill = "Année", shape = "Année") +
  theme_minimal(base_size = 13) +
  theme(plot.title      = element_text(face = "bold", size = 15),
        axis.title      = element_text(face = "bold"),
        axis.title.x    = element_text(margin = margin(t = 12)),
        axis.title.y    = element_text(margin = margin(r = 12)),
        legend.position = "top")

ggsave("Figure6_NMDS.pdf", path = dossier_figures,
       width = 18, height = 14, scale = 1.3, units = "cm", dpi = 500)


# --- 4.5 Changement par site (Bray-Curtis 2000 -> 2025) ---------------
bc_by_site <- sapply(seq_along(sites), function(i) {
  vegdist(rbind(mat2000_comm[i, ], mat2025_comm[i, ]), method = "bray")[1]
})

coords2000 <- coords3[meta$Annee == "2000", , drop = FALSE]
coords2025 <- coords3[meta$Annee == "2025", , drop = FALSE]

dyn_df <- data.frame(
  Site      = sites,
  BC_site   = as.numeric(bc_by_site),
  Eucl_NMDS = sqrt(rowSums((coords2025 - coords2000)^2)),
  Delta_RS  = richesse_df$Delta
)

cat(sprintf("Spearman BC_site ~ Eucl_NMDS : ρ = %.3f\n",
            cor(dyn_df$BC_site, dyn_df$Eucl_NMDS, method = "spearman")))
cat(sprintf("BC par site : médiane %.3f (min %.3f, max %.3f)\n",
            median(dyn_df$BC_site), min(dyn_df$BC_site), max(dyn_df$BC_site)))

# Précision des coordonnées de 2000 (xy_radius, en m, InfoFlora)
precision_2000 <- df2000 %>%
  distinct(releve, xy_radius) %>%
  mutate(Site = nom_site(releve))
sites_20m <- precision_2000$Site[precision_2000$xy_radius > 5]


# --- 4.6 Figure F.2 : Bray-Curtis par site ----------------------------
dyn_plot <- dyn_df %>%
  arrange(desc(BC_site)) %>%
  mutate(Site      = factor(Site, levels = Site),
         Precision = ifelse(Site %in% sites_20m, "±20 m", "±5 m"))

ggplot(dyn_plot, aes(x = BC_site, y = Site)) +
  geom_vline(xintercept = median(dyn_df$BC_site),
             linetype = "dashed", color = "red3", linewidth = 0.8) +
  geom_point(aes(shape = Precision, color = Precision), size = 3) +
  scale_shape_manual(values = c("±5 m" = 16, "±20 m" = 17),
                     name = "Précision des coordonnées de 2000") +
  scale_color_manual(values = c("±5 m" = "grey25", "±20 m" = "#F4A261"),
                     name = "Précision des coordonnées de 2000") +
  annotate("text",
           x = median(dyn_df$BC_site) + 0.008, y = nrow(dyn_plot) - 0.5,
           label = sprintf("médiane = %s",
                           format(round(median(dyn_df$BC_site), 3), decimal.mark = ",")),
           hjust = 0, color = "red3", size = 4, fontface = "bold") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(title = "Dynamique de composition par site (2000 → 2025)",
       x = "Distance de Bray-Curtis (2000 vs 2025)", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title      = element_text(face = "bold", size = 15),
        axis.title.x    = element_text(face = "bold", margin = margin(t = 12)),
        legend.position = "top")

ggsave("FigureF2_BC_dynamique.svg", path = dossier_figures,
       width = 16, height = 18, units = "cm", bg = "white")


# --- 4.7 Turnover et nestedness (betapart, Sørensen) ------------------
# Turnover : remplacement d'espèces ; nestedness : perte sans remplacement.
mat2000_pa <- decostand(mat2000_comm, method = "pa")
mat2025_pa <- decostand(mat2025_comm, method = "pa")

beta_result <- beta.pair(rbind(mat2000_pa, mat2025_pa), index.family = "sorensen")

# Diagonale du bloc 2000 x 2025 : chaque site comparé à lui-même
n <- nrow(mat2000_pa)
diag_paires <- function(d) as.matrix(d)[1:n, (n + 1):(2 * n)][cbind(1:n, 1:n)]

beta_df <- data.frame(
  Site       = rownames(mat2000_pa),
  Turnover   = diag_paires(beta_result$beta.sim),
  Nestedness = diag_paires(beta_result$beta.sne),
  Total      = diag_paires(beta_result$beta.sor)
)

cat("Bêta total médian  :", round(median(beta_df$Total), 3), "\n")
cat("Turnover médian    :", round(median(beta_df$Turnover), 3), "\n")
cat("Nestedness médiane :", round(median(beta_df$Nestedness), 3), "\n")


# --- 4.8 Figure 7 : turnover et nestedness par site -------------------
beta_long <- beta_df %>%
  pivot_longer(c(Turnover, Nestedness), names_to = "Composante", values_to = "Valeur") %>%
  arrange(desc(Total)) %>%
  mutate(Site       = factor(Site, levels = unique(Site)),
         Composante = factor(Composante, levels = c("Turnover", "Nestedness")))

ggplot(beta_long, aes(x = Valeur, y = Site, fill = Composante)) +
  # reverse = TRUE : turnover à gauche, dans l'ordre de la légende
  geom_col(position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c("Turnover" = "#457B9D", "Nestedness" = "#BFD7EA"),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(title = "Décomposition de la bêta-diversité par site (2000 → 2025)",
       x = "Dissimilarité de Sørensen", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title      = element_text(face = "bold", size = 11),
        axis.title.x    = element_text(face = "bold", margin = margin(t = 9)),
        legend.position = "top")

ggsave("Figure7_betapart.svg", path = dossier_figures,
       width = 15, height = 18, units = "cm", bg = "white")


# ======================================================================
# 5. SOL (2025 seulement)
# ======================================================================

sol <- lire_csv("sol_2025.csv") %>%
  arrange(Releve) %>%
  mutate(Site = nom_site(Releve))

vars_sol <- c("pH H2O", "CEC", "HR (%)", "PAF (%)", "Azote", "Carbone", "C/N")


# --- 5.1 Statistiques descriptives ------------------------------------
sol_stats <- sol %>%
  select(all_of(vars_sol)) %>%
  pivot_longer(everything(), names_to = "Variable") %>%
  group_by(Variable) %>%
  summarise(Moyenne = mean(value, na.rm = TRUE),
            ET      = sd(value, na.rm = TRUE),
            Mediane = median(value, na.rm = TRUE),
            Min     = min(value, na.rm = TRUE),
            Max     = max(value, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(CV_pct = 100 * ET / Moyenne) %>%
  arrange(match(Variable, vars_sol))

print(sol_stats, digits = 3)


# --- 5.2 Figure 3 : corrélations entre variables de sol ---------------
sol_mat <- sol %>%
  select(all_of(vars_sol)) %>%
  rename(pH = `pH H2O`, MO = `PAF (%)`, Hum = `HR (%)`, N = Azote, C = Carbone) %>%
  as.matrix()

cor_sol <- cor(sol_mat, use = "pairwise.complete.obs", method = "spearman")
print(round(cor_sol, 2))

png(file.path(dossier_figures, "Figure3_corrplot_sol.png"),
    width = 9, height = 9, units = "cm", res = 300, pointsize = 7)
corrplot(cor_sol, method = "color", type = "upper", diag = FALSE,
         col = COL2("RdBu", 200)[30:170],
         tl.col = "black", tl.cex = 1, tl.srt = 45, cl.cex = 0.9,
         addCoef.col = "black", number.cex = 0.9,
         mar = c(0, 0, 3, 0))
title("Corrélations entre variables de sol", cex.main = 1.1, line = 2)
dev.off()


# --- 5.3 Sol ~ richesse 2025 ------------------------------------------
sol_rs <- sol %>%
  select(Site, all_of(vars_sol)) %>%
  left_join(richesse_df %>% select(Site, Richesse_2025), by = "Site")

afficher_sol_richesse <- function() {
  for (v in vars_sol) {
    t <- suppressWarnings(cor.test(sol_rs[[v]], sol_rs$Richesse_2025, method = "spearman"))
    cat(sprintf("  %-10s ρ = %+.3f, p = %.3f\n", v, t$estimate, t$p.value))
  }
}

cat("\nSpearman, variables de sol ~ richesse 2025 :\n")
afficher_sol_richesse()


# ======================================================================
# 6. VALEURS INDICATRICES DE LANDOLT (CWM)
# ======================================================================
# T = température, K = continentalité, L = lumière, F = humidité,
# R = réaction (pH), N = nutriments.

indicateurs <- c("T", "K", "L", "F", "R", "N")
cols_cwm    <- paste0("CWM_", indicateurs)


# --- 6.1 Flora Indicativa ---------------------------------------------
landolt_raw <- lire_csv("landolt_flora_indicativa.csv")

# "5v", "4^" : on garde le chiffre ; "x" et "-" deviennent NA
clean_landolt_val <- function(x) {
  x <- gsub("[^0-9.]", "", as.character(x))
  suppressWarnings(as.numeric(x))
}

landolt <- landolt_raw %>%
  select(taxon = Taxon, T, K, L, F, R, N) %>%
  mutate(across(all_of(indicateurs), clean_landolt_val),
         taxon_clean = clean_species_name(taxon))

# Synonymes de Flora Indicativa (2010)
landolt$taxon_clean[landolt$taxon_clean == "ononis procurrens"]    <- "ononis repens"
landolt$taxon_clean[landolt$taxon_clean == "ranunculus nemorosus"] <- "ranunculus tuberosus"

# Doublons après nettoyage ("Festuca ovina" et "Festuca ovina aggr.") :
# l'entrée stricte passe avant l'agrégat, puis première valeur non
# manquante par indicateur.
landolt <- landolt %>%
  mutate(est_aggr = grepl("aggr\\.|agg\\.|s\\.l\\.", taxon)) %>%
  group_by(taxon_clean) %>%
  arrange(est_aggr, .by_group = TRUE) %>%
  summarise(across(all_of(indicateurs), ~ first(na.omit(.), default = NA_real_)),
            .groups = "drop")

# Taxons regroupés en 1.4 : moyenne des espèces concernées
ajout_landolt <- function(nom, especes) {
  v <- landolt[landolt$taxon_clean %in% especes, indicateurs]
  data.frame(taxon_clean = nom, t(colMeans(v, na.rm = TRUE)))
}
landolt <- bind_rows(
  landolt,
  ajout_landolt("rhinanthus indet", c("rhinanthus alectorolophus", "rhinanthus minor")),
  ajout_landolt("sedum indet", c("sedum acre", "sedum sexangulare")),
  ajout_landolt("asperula indet", "asperula cynanchica")
)


# --- 6.2 Appariement --------------------------------------------------
mes_sp <- union(colnames(mat2000), colnames(mat2025))
n_ok   <- sum(mes_sp %in% landolt$taxon_clean)
cat(sprintf("\nAppariement Landolt : %d / %d taxons (%.1f %%)\n",
            n_ok, length(mes_sp), 100 * n_ok / length(mes_sp)))
cat("Taxons non appariés (les genres sont attendus) :\n")
print(setdiff(mes_sp, landolt$taxon_clean))


# --- 6.3 Calcul des CWM -----------------------------------------------
# CWM = somme(poids x valeur) / somme(poids), sur les matrices complètes.
#   "pondere"     : poids = recouvrement (analyse principale)
#   "non_pondere" : poids = 1 par espèce présente
#   "dominantes"  : pondéré, limité aux 10 espèces les plus recouvrantes

# Part de chaque espèce parmi les 10 dominantes. Les ex aequo au 10e rang
# se partagent les places restantes (10 espèces exactement par placette).
part_10_dominantes <- function(ab, n_dom = 10) {
  part <- as.numeric(ab > 0)
  if (sum(ab > 0) <= n_dom) return(part)
  seuil    <- sort(ab[ab > 0], decreasing = TRUE)[n_dom]
  part     <- as.numeric(ab > seuil)
  ex_aequo <- ab == seuil
  part[ex_aequo] <- (n_dom - sum(ab > seuil)) / sum(ex_aequo)
  part
}

compute_CWM <- function(mat, landolt_df, methode = "pondere") {
  sp_names <- colnames(mat)
  results  <- matrix(NA, nrow = nrow(mat), ncol = length(indicateurs),
                     dimnames = list(rownames(mat), cols_cwm))
  for (i in seq_len(nrow(mat))) {
    abund <- as.numeric(mat[i, ])
    poids <- abund
    if (methode == "non_pondere") poids <- as.numeric(abund > 0)
    if (methode == "dominantes")  poids <- abund * part_10_dominantes(abund)
    for (ind in indicateurs) {
      vals <- landolt_df[[ind]][match(sp_names, landolt_df$taxon_clean)]
      ok   <- poids > 0 & !is.na(vals)
      if (sum(ok) == 0) next
      results[i, paste0("CWM_", ind)] <- sum(poids[ok] * vals[ok]) / sum(poids[ok])
    }
  }
  as.data.frame(results)
}


# --- 6.4 Wilcoxon appariés --------------------------------------------
tester_CWM <- function(c2000, c2025, methode) {
  res <- data.frame()
  for (ind in indicateurs) {
    col <- paste0("CWM_", ind)
    ok  <- !is.na(c2025[[col]]) & !is.na(c2000[[col]])
    w   <- wilcox.test(c2025[[col]][ok], c2000[[col]][ok], paired = TRUE, exact = FALSE)
    res <- rbind(res, data.frame(
      Methode = methode, Indicateur = ind,
      Delta_median = median(c2025[[col]][ok] - c2000[[col]][ok]),
      V = unname(w$statistic), p_value = w$p.value, Signif = etoiles(w$p.value)))
  }
  res
}

cwm_2000 <- compute_CWM(mat2000, landolt)
cwm_2025 <- compute_CWM(mat2025, landolt)
cwm_results <- tester_CWM(cwm_2000, cwm_2025, "Pondéré")

cwm_np_2000  <- compute_CWM(mat2000, landolt, "non_pondere")
cwm_np_2025  <- compute_CWM(mat2025, landolt, "non_pondere")
cwm_dom_2000 <- compute_CWM(mat2000, landolt, "dominantes")
cwm_dom_2025 <- compute_CWM(mat2025, landolt, "dominantes")

cwm_results_sens <- rbind(
  tester_CWM(cwm_np_2000,  cwm_np_2025,  "Non pondéré"),
  tester_CWM(cwm_dom_2000, cwm_dom_2025, "10 dominantes")
)

cat("\nCWM Landolt, Wilcoxon apparié (2025 vs 2000) :\n")
print(cwm_results, digits = 3, row.names = FALSE)
cat("\nCWM, variantes :\n")
print(cwm_results_sens, digits = 3, row.names = FALSE)

# Différences par site (utilisées en 6.5, 9 et 11.3)
delta_cwm_site <- cwm_2025[, cols_cwm] - cwm_2000[, cols_cwm]


# --- 6.5 Figure 8 : variation des CWM par site ------------------------
cols_ind <- c("T" = "#E9A03B", "K" = "#9C89B8", "L" = "#F2D16B",
              "F" = "#6FA8DC", "R" = "#B5A48B", "N" = "#7FB77E")

delta_cwm <- delta_cwm_site %>%
  pivot_longer(everything(), names_to = "Indicateur", values_to = "Delta") %>%
  mutate(Indicateur = factor(gsub("CWM_", "", Indicateur), levels = indicateurs))

# Wilcoxon sur les différences, équivalent au test apparié de 6.4
sig_cwm <- delta_cwm %>%
  group_by(Indicateur) %>%
  summarise(p = wilcox.test(Delta, mu = 0)$p.value, .groups = "drop") %>%
  mutate(etoiles  = cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
                        labels = c("***", "**", "*", "")),
         y_etoile = max(delta_cwm$Delta) + 0.05)

# Indicateurs significatifs en gras, les autres en gris
face_x <- ifelse(sig_cwm$p < 0.05, "bold", "plain")
col_x  <- ifelse(sig_cwm$p < 0.05, "black", "grey55")

ggplot(delta_cwm, aes(x = Indicateur, y = Delta)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  # deux couches superposées : donne la teinte et le contour actuels
  geom_boxplot(aes(fill = Indicateur), outlier.shape = NA, width = 0.6, alpha = 0.6) +
  geom_boxplot(aes(fill = Indicateur), outlier.shape = NA, width = 0.6, alpha = 0.35) +
  geom_jitter(aes(fill = Indicateur),
              position = position_jitter(width = 0.15, height = 0, seed = 42),
              shape = 21, size = 1.3, color = "white", stroke = 0.2, alpha = 0.9) +
  geom_text(data = sig_cwm, aes(y = y_etoile, label = etoiles), size = 4) +
  scale_fill_manual(values = cols_ind, guide = "none") +
  labs(title = "Variation des valeurs indicatrices de Landolt (2025 − 2000)",
       x = NULL, y = "Δ CWM pondéré") +
  theme_minimal(base_size = 10) +
  theme(plot.title   = element_text(face = "bold", size = 12),
        axis.text.x  = element_text(size = 10, face = face_x, color = col_x),
        axis.title.y = element_text(margin = margin(r = 10)))

ggsave("Figure8_CWM_Landolt.svg", path = dossier_figures,
       width = 15, height = 9, units = "cm", bg = "white")


# --- 6.6 CWM 2025 ~ sol -----------------------------------------------
df_engrais <- data.frame(Site  = rownames(mat2025),
                         CWM_N = cwm_2025$CWM_N,
                         CWM_L = cwm_2025$CWM_L) %>%
  left_join(sol %>% select(Site, `C/N`, `PAF (%)`), by = "Site")

test_N <- suppressWarnings(cor.test(df_engrais$CWM_N, df_engrais$`C/N`, method = "spearman"))
test_L <- suppressWarnings(cor.test(df_engrais$CWM_L, df_engrais$`PAF (%)`, method = "spearman"))

cat(sprintf("\nCWM_N ~ C/N       : ρ = %+.3f, p = %.3f\n", test_N$estimate, test_N$p.value))
cat(sprintf("CWM_L ~ MO (PAF)  : ρ = %+.3f, p = %.3f\n", test_L$estimate, test_L$p.value))

# CWM R ~ pH : vérifie que les valeurs indicatrices reflètent le sol
# mesuré, avec et sans pondération
d_R <- data.frame(Site      = rownames(mat2025),
                  R_pond    = cwm_2025$CWM_R,
                  R_nonpond = cwm_np_2025$CWM_R) %>%
  left_join(select(sol, Site, `pH H2O`), by = "Site")

test_R    <- suppressWarnings(cor.test(d_R$R_pond,    d_R$`pH H2O`, method = "spearman"))
test_R_np <- suppressWarnings(cor.test(d_R$R_nonpond, d_R$`pH H2O`, method = "spearman"))

cat(sprintf("CWM_R ~ pH (pondéré)      : ρ = %+.3f, p = %.4f\n", test_R$estimate, test_R$p.value))
cat(sprintf("CWM_R ~ pH (non pondéré)  : ρ = %+.3f, p = %.2e\n", test_R_np$estimate, test_R_np$p.value))

# N ~ C/N et L ~ MO sans pondération, pour comparaison avec R ~ pH
d_np <- data.frame(Site  = rownames(mat2025),
                   N_np  = cwm_np_2025$CWM_N,
                   L_np  = cwm_np_2025$CWM_L) %>%
  left_join(select(sol, Site, `C/N`, `PAF (%)`), by = "Site")
test_N_np <- suppressWarnings(cor.test(d_np$N_np, d_np$`C/N`,     method = "spearman"))
test_L_np <- suppressWarnings(cor.test(d_np$L_np, d_np$`PAF (%)`, method = "spearman"))
cat(sprintf("CWM_N ~ C/N (non pondéré) : ρ = %+.3f, p = %.3f\n", test_N_np$estimate, test_N_np$p.value))
cat(sprintf("CWM_L ~ MO (non pondéré)  : ρ = %+.3f, p = %.3f\n", test_L_np$estimate, test_L_np$p.value))


# ======================================================================
# 7. ESPÈCES INDICATRICES (IndVal)
# ======================================================================
# Toutes les espèces, pour inclure celles apparues en 2025.

all_sp <- union(colnames(mat2000), colnames(mat2025))

mat2000_full <- mat2000
mat2025_full <- mat2025
for (sp in setdiff(all_sp, colnames(mat2000_full))) mat2000_full[[sp]] <- 0
for (sp in setdiff(all_sp, colnames(mat2025_full))) mat2025_full[[sp]] <- 0
mat_all_full <- rbind(mat2000_full[, all_sp], mat2025_full[, all_sp])

# Permutations à l'intérieur des sites, comme la PERMANOVA. 9999
# permutations pour permettre la correction des tests multiples.
set.seed(42)
indval2 <- multipatt(mat_all_full, cluster = meta$Annee, func = "IndVal.g",
                     control = how(nperm = 9999, blocks = meta$Site))

indval_df <- data.frame(
  Espece  = rownames(indval2$sign),
  Stat    = indval2$sign$stat,
  p_value = indval2$sign$p.value,
  Groupe  = ifelse(indval2$sign[, "s.2000"] == 1, "2000", "2025")
)
# A = spécificité, B = fidélité, pour le groupe retenu
indval_df$A <- ifelse(indval_df$Groupe == "2000", indval2$A[, "2000"], indval2$A[, "2025"])
indval_df$B <- ifelse(indval_df$Groupe == "2000", indval2$B[, "2000"], indval2$B[, "2025"])

# Correction FDR sur tous les taxons testés, avant le filtre
indval_df$p_fdr <- p.adjust(indval_df$p_value, method = "fdr")

indval_df <- indval_df %>%
  filter(!is.na(p_value), p_value <= 0.05) %>%
  arrange(Groupe, desc(Stat))

cat("\nEspèces indicatrices (IndVal, p ≤ 0,05) :\n")
print(indval_df, digits = 3, row.names = FALSE)
cat("Dont robustes après correction (p_fdr ≤ 0,05) :",
    sum(indval_df$p_fdr <= 0.05), "\n")


# ======================================================================
# 8. RDA : COMPOSITION 2025 ~ SOL
# ======================================================================

# Transformation de Hellinger (données d'abondance)
mat2025_hel <- decostand(mat2025, method = "hellinger")

env <- sol %>%
  select(Site, `pH H2O`, CEC, `PAF (%)`, `C/N`, Azote) %>%
  rename(pH = `pH H2O`, MO = `PAF (%)`, CN = `C/N`, N = Azote) %>%
  as.data.frame()
rownames(env) <- env$Site
env <- env[rownames(mat2025_hel), c("pH", "CEC", "MO", "CN", "N")]

stopifnot(identical(rownames(env), rownames(mat2025_hel)))


# --- 8.1 Colinéarité (VIF < 10) ---------------------------------------
rda_full <- rda(mat2025_hel ~ ., data = env)
cat("\nVIF :\n"); print(vif.cca(rda_full))


# --- 8.2 Sélection descendante ----------------------------------------
set.seed(42)
sel <- ordistep(rda_full, direction = "backward",
                permutations = how(nperm = 999), trace = FALSE)
cat("\nSélection descendante :\n"); print(sel$anova)


# --- 8.3 Modèle retenu ------------------------------------------------
rda_final <- rda(formula(sel), data = env)
cat("Formule retenue :", deparse(formula(rda_final)), "\n")

set.seed(42)
rda_test   <- anova(rda_final, permutations = how(nperm = 999))
set.seed(42)
rda_axes   <- anova(rda_final, by = "axis",   permutations = how(nperm = 999))
set.seed(42)
# "margin" : chaque variable testée en présence des autres
rda_margin <- anova(rda_final, by = "margin", permutations = how(nperm = 999))

cat("\nTest global :\n");       print(rda_test)
cat("\nTest par axe :\n");      print(rda_axes)
cat("\nTest par variable :\n"); print(rda_margin)
cat(sprintf("R² ajusté : %.3f\n", RsquareAdj(rda_final)$adj.r.squared))


# --- 8.4 Scores -------------------------------------------------------
sc_sites <- scores(rda_final, display = "sites")
sc_sp    <- scores(rda_final, display = "species")
sc_env   <- scores(rda_final, display = "bp")

df_sites <- data.frame(RDA1 = sc_sites[, 1], RDA2 = sc_sites[, 2])
df_env   <- data.frame(RDA1 = sc_env[, 1],   RDA2 = sc_env[, 2],   Variable = rownames(sc_env))


# --- 8.5 Figure 9 : triplot RDA ---------------------------------------
df_env9 <- df_env %>% mutate(Variable = ifelse(Variable == "CN", "C/N", Variable))
df_sp9  <- data.frame(RDA1 = sc_sp[, 1], RDA2 = sc_sp[, 2],
                      Espece = str_to_sentence(rownames(sc_sp)))

# Les 10 espèces les mieux représentées sur les deux premiers axes
df_sp_top <- df_sp9[order(rowSums(sc_sp[, 1:2]^2), decreasing = TRUE)[1:10], ]

# Flèches des espèces étirées à environ 70 % de l'étendue des sites
mult_sp <- 0.7 * max(abs(df_sites[, 1:2])) / max(abs(df_sp_top[, 1:2]))

# Points invisibles le long des flèches de sol, pour que les noms
# d'espèces s'en écartent
obst_env <- do.call(rbind, lapply(seq_len(nrow(df_env9)), function(i) {
  t <- seq(0.15, 1.12, length.out = 12)
  data.frame(x = df_env9$RDA1[i] * t, y = df_env9$RDA2[i] * t, lab = "")
}))

lab_sp <- rbind(
  data.frame(x = df_sp_top$RDA1 * mult_sp, y = df_sp_top$RDA2 * mult_sp,
             lab = df_sp_top$Espece),
  obst_env)

# Part de la variance totale portée par chaque axe
pct_axes <- 100 * rda_final$CCA$eig[1:2] / rda_final$tot.chi

ggplot() +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(data = df_sites, aes(RDA1, RDA2),
             color = "#2A9D8F", size = 1.8, alpha = 0.7) +
  geom_segment(data = df_sp_top,
               aes(x = 0, y = 0, xend = RDA1 * mult_sp, yend = RDA2 * mult_sp),
               arrow = arrow(length = unit(0.12, "cm")),
               color = "grey60", linewidth = 0.3) +
  geom_segment(data = df_env9, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "#E63946", linewidth = 0.8) +
  geom_label(data = df_env9, aes(RDA1 * 1.12, RDA2 * 1.12, label = Variable),
             color = "#E63946", fill = "white", fontface = "bold", size = 3) +
  geom_label_repel(data = lab_sp, aes(x, y, label = lab),
                   size = 2.5, color = "grey30", fontface = "italic",
                   fill = alpha("white", 0.6), label.size = NA, label.padding = 0.08,
                   max.overlaps = Inf, min.segment.length = Inf, point.size = 3, seed = 42) +
  labs(title = "RDA : composition floristique 2025 ~ variables de sol",
       x = sprintf("RDA1 (%.1f %%)", pct_axes[1]),
       y = sprintf("RDA2 (%.1f %%)", pct_axes[2])) +
  theme_minimal(base_size = 10) +
  theme(plot.title       = element_text(face = "bold", size = 12),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank())

ggsave("Figure9_RDA.svg", path = dossier_figures,
       width = 16, height = 13, units = "cm", bg = "white")


# ======================================================================
# 9. TRAJECTOIRES SELON L'UTILISATION (H3)
# ======================================================================
# Prairies et pâturages comparés par Mann-Whitney ; les friches
# sont décrites à part.

cat("\nUtilisation", annee_utilisation, ":\n")
print(table(utilisation$Utilisation, useNA = "ifany"))

df_util <- data.frame(Site          = rownames(mat2025),
                      Delta_RS      = richesse_df$Delta,
                      Delta_RS_corr = richesse_df$Delta_corr,
                      BC_site       = dyn_df$BC_site,
                      Delta_OEA     = richesse_df$Delta_OEA,
                      delta_cwm_site) %>%
  left_join(select(utilisation, Site, Utilisation), by = "Site")

pp <- filter(df_util, Utilisation %in% c("Prairie", "Pâturage"))

res_util <- data.frame()
for (v in c("Delta_RS", "Delta_RS_corr", "BC_site", "Delta_OEA", cols_cwm)) {
  w <- wilcox.test(pp[[v]] ~ pp$Utilisation, exact = FALSE)
  res_util <- rbind(res_util, data.frame(
    Variable     = v,
    Med_Prairie  = median(pp[[v]][pp$Utilisation == "Prairie"]),
    Med_Paturage = median(pp[[v]][pp$Utilisation == "Pâturage"]),
    W = unname(w$statistic), p_value = w$p.value, Signif = etoiles(w$p.value)))
}

cat("\nPrairies vs pâturages (Mann-Whitney) :\n")
print(res_util, digits = 3, row.names = FALSE)
cat("\nFriches :\n")
print(filter(df_util, Utilisation == "Friche"), digits = 3, row.names = FALSE)


# --- 9.1 Figure 10 : variations selon l'utilisation (2004 et 2025) ----
# Les deux classifications côte à côte, quelle que soit la valeur de
# annee_utilisation. Les friches (deux selon les fiches, une en 2025) ne
# sont pas représentées (valeurs dans le Tableau 7).
classer_util <- function(x) case_when(grepl("^Friche", x) ~ "Friche",
                                      grepl("^Pr", x)     ~ "Prairie",
                                      grepl("^P", x)      ~ "Pâturage")

util_deux <- df2025 %>%
  distinct(releve, utilisation_2004, utilisation_2025) %>%
  mutate(Site   = nom_site(releve),
         `2004` = classer_util(utilisation_2004),
         `2025` = classer_util(utilisation_2025)) %>%
  select(Site, `2004`, `2025`) %>%
  pivot_longer(-Site, names_to = "Classement", values_to = "Utilisation")

vars_util <- c(Delta_RS      = "Δ richesse brute",
               Delta_RS_corr = "Δ richesse corrigée",
               Delta_OEA     = "Δ proportion OEA",
               CWM_N         = "Δ valeur N")

fig_util <- df_util %>%
  select(Site, all_of(names(vars_util))) %>%
  pivot_longer(-Site, names_to = "Variable", values_to = "Valeur") %>%
  left_join(util_deux, by = "Site", relationship = "many-to-many") %>%
  filter(Utilisation %in% c("Prairie", "Pâturage")) %>%
  mutate(Variable    = factor(vars_util[Variable], levels = vars_util),
         Utilisation = factor(Utilisation, levels = c("Prairie", "Pâturage")),
         Classement  = factor(Classement, levels = c("2004", "2025")))

# Effectifs prairies / pâturages pour les étiquettes de l'axe x
n_class <- fig_util %>%
  filter(Variable == vars_util[[1]]) %>%
  group_by(Classement) %>%
  summarise(n = sprintf("%d / %d", sum(Utilisation == "Prairie"),
                        sum(Utilisation == "Pâturage")), .groups = "drop")
lab_x <- setNames(sprintf(c("Fiches 2004\n(n = %s)", "Utilisation 2025\n(n = %s)"), n_class$n),
                  as.character(n_class$Classement))

# Mann-Whitney prairies vs pâturages, par variable et par classification
etendues <- fig_util %>%
  group_by(Variable) %>%
  summarise(ymax = max(Valeur), etendue = diff(range(Valeur)), .groups = "drop")

sig_util <- fig_util %>%
  group_by(Variable, Classement) %>%
  summarise(p = wilcox.test(Valeur[Utilisation == "Prairie"],
                            Valeur[Utilisation == "Pâturage"], exact = FALSE)$p.value,
            .groups = "drop") %>%
  left_join(etendues, by = "Variable") %>%
  mutate(etoiles   = as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                      labels = c("***", "**", "*", ""))),
         x         = as.numeric(Classement),
         y_crochet = ymax + 0.08 * etendue,
         y_pied    = ymax + 0.05 * etendue,
         y_etoile  = ymax + 0.10 * etendue)

cat("\nFigure 10, p de Mann-Whitney par classification :\n")
print(as.data.frame(select(sig_util, Variable, Classement, p)), digits = 3, row.names = FALSE)

sig_trace <- filter(sig_util, etoiles != "")

ggplot(fig_util, aes(x = Classement, y = Valeur, fill = Utilisation)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.7,
               outlier.shape = NA, alpha = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0,
                                             dodge.width = 0.8, seed = 42),
             shape = 21, size = 1.2, color = "white", stroke = 0.2) +
  # crochet prairies / pâturages, un par classification
  geom_segment(data = sig_trace, aes(x = x - 0.2, xend = x + 0.2, y = y_crochet, yend = y_crochet),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = sig_trace, aes(x = x - 0.2, xend = x - 0.2, y = y_pied, yend = y_crochet),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = sig_trace, aes(x = x + 0.2, xend = x + 0.2, y = y_pied, yend = y_crochet),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = sig_trace, aes(x = x, y = y_etoile, label = etoiles),
            vjust = 0, size = 5, inherit.aes = FALSE) +
  facet_wrap(~ Variable, scales = "free_y", nrow = 2) +
  scale_x_discrete(labels = lab_x) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  scale_fill_manual(values = c("Prairie" = "#A7C957", "Pâturage" = "#BC8A5F"),
                    labels = c("Prairie" = "Prairies", "Pâturage" = "Pâturages"),
                    name = NULL) +
  labs(title = "Variations 2000 → 2025 selon l'utilisation", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(plot.title         = element_text(face = "bold", size = 12),
        strip.text         = element_text(face = "bold", size = 10),
        axis.text.x        = element_text(face = "bold"),
        legend.position    = "top",
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank())

ggsave("Figure10_utilisation.svg", path = dossier_figures,
       width = 15, height = 13, units = "cm", bg = "white")

# Sites dont l'utilisation diffère entre les fiches et 2025 (lecture
# de la 4.5)
df_util %>%
  filter(Site %in% c("R1_boecourt", "R2_boecourt", "R3_boecourt", "R1_soulce",
                     "R2_soubey", "R1_combe", "R2_combe", "R3_combe")) %>%
  select(Site, Delta_RS, Delta_OEA, CWM_N) %>%
  print(digits = 3, row.names = FALSE)


# ======================================================================
# 10. EXPORT DE LA LISTE D'ESPÈCES
# ======================================================================

sheet_2000 <- liste2000 %>%
  distinct(Espece = original_taxon, Nom_analyse = taxon) %>%
  mutate(Statut = ifelse(Nom_analyse %in% communes, "Commun", "Uniquement 2000")) %>%
  arrange(Espece)

sheet_2025 <- long2025 %>%
  distinct(Espece = especes_terrain, Nom_analyse = taxon) %>%
  mutate(Statut = ifelse(Nom_analyse %in% communes, "Commun", "Uniquement 2025")) %>%
  arrange(Espece)

write_xlsx(list("2000" = sheet_2000, "2025" = sheet_2025, "Ramenes_au_genre" = cas_genre),
           file.path(dossier_resultats, "Liste_especes_PPS.xlsx"))


# ======================================================================
# 11. CONTRÔLES ET ANALYSES DE SENSIBILITÉ
# ======================================================================

# --- 11.1 Richesse : t-test apparié -----------------------------------
shap   <- shapiro.test(richesse_df$Delta)
t_test <- t.test(richesse_df$Richesse_2025, richesse_df$Richesse_2000, paired = TRUE)
cat(sprintf("\n11.1 Shapiro-Wilk sur Δ : W = %.3f, p = %.3f\n", shap$statistic, shap$p.value))
cat(sprintf("     t-test apparié : t = %.2f, ddl = %d, p = %.2e\n",
            t_test$statistic, t_test$parameter, t_test$p.value))


# --- 11.2 Dactylis et Cynosurus gardés à R2_soubey --------------------
rs_sens  <- as.numeric(specnumber(mat2025_sens))
w_sens   <- wilcox.test(rs_sens, richesse_df$Richesse_2000, paired = TRUE, exact = FALSE)
cwm_sens <- tester_CWM(cwm_2000, compute_CWM(mat2025_sens, landolt), "Soubey inclus")

cat(sprintf("\n11.2 Soubey inclus : richesse moyenne 2025 = %.2f, Wilcoxon p = %.2e\n",
            mean(rs_sens), w_sens$p.value))
print(cwm_sens, digits = 3, row.names = FALSE)


# --- 11.3 Niveau de l'objet PPS (n = 22) ------------------------------
# Les sites d'un même objet ne sont pas indépendants : médiane par objet,
# puis Wilcoxon sur un échantillon.
par_objet <- data.frame(Site          = rownames(mat2025),
                        Delta_RS      = richesse_df$Delta,
                        Delta_RS_corr = richesse_df$Delta_corr,
                        Delta_OEA     = richesse_df$Delta_OEA,
                        delta_cwm_site) %>%
  left_join(objets %>% select(Site, objet), by = "Site") %>%
  group_by(objet) %>%
  summarise(across(-Site, median), n_sites = n(), .groups = "drop")

afficher_niveau_objet <- function() {
  for (v in c("Delta_RS", "Delta_RS_corr", "Delta_OEA", cols_cwm)) {
    w <- wilcox.test(par_objet[[v]], mu = 0, exact = FALSE)
    cat(sprintf("  %-14s Δ médian = %+.3f | p = %.4f %s\n",
                v, median(par_objet[[v]]), w$p.value, etoiles(w$p.value)))
  }
}

cat(sprintf("\n11.3 Niveau objet (n = %d objets) :\n", nrow(par_objet)))
afficher_niveau_objet()


# --- 11.4 Précision des coordonnées de 2000 ---------------------------
afficher_precision <- function() {
  print(table(precision_2000$xy_radius))
  dyn_df %>%
    mutate(Rang_BC = rank(-BC_site)) %>%
    filter(Site %in% sites_20m) %>%
    select(Site, BC_site, Rang_BC, Delta_RS) %>%
    print(row.names = FALSE)
}

cat("\n11.4 Précision des coordonnées 2000 (m) :\n")
afficher_precision()


# --- 11.5 Dates de relevé ---------------------------------------------
dates_2000 <- df2000 %>% distinct(releve, obs_year, obs_month, obs_day)

dates_2025 <- df2025 %>%
  distinct(releve, date_releve) %>%
  mutate(date_2025 = as.Date(date_releve, format = "%d.%m.%y"),
         doy_2025  = as.integer(format(date_2025, "%j")))

ecart <- dates_2000 %>%
  mutate(doy_2000 = as.integer(format(as.Date(sprintf("%d-%02d-%02d",
                                                      obs_year, obs_month, obs_day)), "%j"))) %>%
  left_join(dates_2025 %>% select(releve, doy_2025), by = "releve") %>%
  mutate(Site  = nom_site(releve),
         Ecart = doy_2025 - doy_2000) %>%
  left_join(dyn_df %>% select(Site, BC_site, Delta_RS), by = "Site")

sans_combe <- filter(ecart, !Site %in% c("R1_combe", "R2_combe", "R3_combe", "R4_combe"))

rho <- function(x, y) {
  t <- suppressWarnings(cor.test(x, y, method = "spearman"))
  sprintf("ρ = %+.2f, p = %.3f", t$estimate, t$p.value)
}

afficher_dates <- function() {
  print(table(dates_2000$obs_year, dates_2000$obs_month))
  cat("Relevés 2025 : du", format(min(dates_2025$date_2025)),
      "au", format(max(dates_2025$date_2025)), "\n")
}

afficher_ecart <- function() {
  cat("  Écart ~ ΔRS                :", rho(ecart$Ecart, ecart$Delta_RS), "\n")
  cat("  Écart ~ Bray-Curtis        :", rho(ecart$Ecart, ecart$BC_site), "\n")
  cat("  Écart ~ ΔRS, sans La Combe :", rho(sans_combe$Ecart, sans_combe$Delta_RS), "\n")
}

cat("\n11.5 Relevés historiques par année et par mois :\n")
afficher_dates()
cat(sprintf("Écart de date (jours, 2025 - 2000) : médiane %g, de %g à %g\n",
            median(ecart$Ecart), min(ecart$Ecart), max(ecart$Ecart)))
afficher_ecart()


# ======================================================================
# 12. VERSIONS DES LOGICIELS
# ======================================================================
cat("\n", R.version.string, "\n")
for (p in c("vegan", "indicspecies", "betapart", "ggplot2", "writexl"))
  cat(sprintf("  %-13s %s\n", p, as.character(packageVersion(p))))

cat("\n=== Analyses terminées ===\n")


# ======================================================================
# 13. RÉSUMÉ DES RÉSULTATS (fichier texte)
# ======================================================================
# Les sorties utiles à la rédaction dans un seul fichier, dont le nom
# indique la position des trois interrupteurs.
# En cas d'erreur pendant cette section, taper sink() dans la console.

fichier_resume <- file.path(dossier_resultats,
                            sprintf("Resultats_PPS_festuca-%s_regroupe-%s_util-%s.txt",
                                    garder_festuca, regrouper_incertains, annee_utilisation))
sink(fichier_resume)
titre <- function(x) cat("\n\n==========", x, "==========\n")

cat("Analyse PPS V10.1 |", format(Sys.time(), "%d.%m.%Y %H:%M"), "\n")
cat("garder_festuca =", garder_festuca,
    "| regrouper_incertains =", regrouper_incertains,
    "| utilisation =", annee_utilisation, "\n")

titre("1. Taxons")
cat("2000 :", length(sp2000), "| 2025 :", length(sp2025),
    "| communs :", length(communes), "| uniquement 2000 :", length(only2000),
    "| uniquement 2025 :", length(only2025), "\n")
cat("Taxons OEA des prairies sèches :", length(taxons_oea), "\n")
cat("Appariement Landolt :", n_ok, "/", length(mes_sp), "\n")
cat("\nTaxons ramenés au genre :\n")
print(as.data.frame(cas_genre), row.names = FALSE)

titre("2. Richesse brute")
cat(sprintf("2000 : %.2f ± %.2f (min %g, max %g)\n",
            mean(rs_2000), sd(rs_2000), min(rs_2000), max(rs_2000)))
cat(sprintf("2025 : %.2f ± %.2f (min %g, max %g)\n",
            mean(rs_2025), sd(rs_2025), min(rs_2025), max(rs_2025)))
cat(sprintf("Wilcoxon apparié : V = %.0f, p = %.2e | Δ médian = %g | baisse %d, hausse %d, stable %d\n",
            w_test$statistic, w_test$p.value, delta_med,
            sum(richesse_df$Delta < 0), sum(richesse_df$Delta > 0),
            sum(richesse_df$Delta == 0)))
cat(sprintf("Vérification : Shapiro p = %.3f | t-test p = %.2e\n",
            shap$p.value, t_test$p.value))

titre("3. Richesse corrigée pour la surface")
print(richesse_corr, digits = 3, row.names = FALSE)

titre("4. Proportion d'espèces OEA des prairies sèches")
cat(sprintf("2000 : %.3f ± %.3f | 2025 : %.3f ± %.3f\n",
            mean(richesse_df$OEA_2000), sd(richesse_df$OEA_2000),
            mean(richesse_df$OEA_2025), sd(richesse_df$OEA_2025)))
cat(sprintf("Wilcoxon apparié : V = %.0f, p = %.2e | Δ médian = %+.3f\n",
            w_oea$statistic, w_oea$p.value, median(richesse_df$Delta_OEA)))

titre("5. Valeurs par site")
par_site <- richesse_df %>%
  select(Site, Richesse_2000, Richesse_2025, Delta, Delta_corr,
         OEA_2000, OEA_2025) %>%
  left_join(select(dyn_df, Site, BC_site), by = "Site") %>%
  left_join(select(beta_df, Site, Turnover, Nestedness), by = "Site") %>%
  left_join(select(utilisation, Site, Utilisation), by = "Site") %>%
  arrange(Delta)
print(par_site, digits = 3, row.names = FALSE)

titre("6. Composition")
print(perma)
print(perma_jacc)
cat("\nbetadisper Bray-Curtis :\n"); print(bd_test)
cat("\nbetadisper Jaccard :\n");     print(bd_test_jacc)
cat(sprintf("\nNMDS stress (k = 3) : %.3f\n", nmds3$stress))
cat(sprintf("Bray-Curtis par site : médiane %.3f (min %.3f, max %.3f)\n",
            median(dyn_df$BC_site), min(dyn_df$BC_site), max(dyn_df$BC_site)))
cat(sprintf("Spearman BC ~ distance NMDS : ρ = %.3f\n",
            cor(dyn_df$BC_site, dyn_df$Eucl_NMDS, method = "spearman")))
cat(sprintf("Spearman BC ~ ΔRS : ρ = %.3f\n",
            cor(dyn_df$BC_site, dyn_df$Delta_RS, method = "spearman")))
cat(sprintf("Sørensen médian : total %.3f | turnover %.3f | nestedness %.3f\n",
            median(beta_df$Total), median(beta_df$Turnover), median(beta_df$Nestedness)))

titre("7. Valeurs de Landolt (CWM)")
cat("Moyennes 2000 :\n"); print(round(colMeans(cwm_2000, na.rm = TRUE), 3))
cat("Moyennes 2025 :\n"); print(round(colMeans(cwm_2025, na.rm = TRUE), 3))
print(cwm_results, digits = 3, row.names = FALSE)
print(cwm_results_sens, digits = 3, row.names = FALSE)

titre("8. Espèces indicatrices (IndVal)")
cat("Taxons testés :", ncol(mat_all_full), "\n")
print(indval_df, digits = 3, row.names = FALSE)
cat("Robustes (p_fdr ≤ 0,05) :", sum(indval_df$p_fdr <= 0.05), "\n")

titre("9. Sol")
print(as.data.frame(sol_stats), digits = 3, row.names = FALSE)
cat("\nSpearman, sol ~ richesse 2025 :\n")
afficher_sol_richesse()
cat(sprintf("CWM_N ~ C/N      : ρ = %+.3f, p = %.3f\n", test_N$estimate, test_N$p.value))
cat(sprintf("CWM_N ~ C/N (non pondéré) : ρ = %+.3f, p = %.3f\n", test_N_np$estimate, test_N_np$p.value))
cat(sprintf("CWM_L ~ MO (PAF) : ρ = %+.3f, p = %.3f\n", test_L$estimate, test_L$p.value))
cat(sprintf("CWM_L ~ MO (non pondéré)  : ρ = %+.3f, p = %.3f\n", test_L_np$estimate, test_L_np$p.value))
cat(sprintf("CWM_R ~ pH (pondéré)     : ρ = %+.3f, p = %.4f\n", test_R$estimate, test_R$p.value))
cat(sprintf("CWM_R ~ pH (non pondéré) : ρ = %+.3f, p = %.2e\n", test_R_np$estimate, test_R_np$p.value))

titre("10. RDA")
cat("VIF :\n"); print(vif.cca(rda_full))
cat("\nSélection descendante :\n"); print(sel$anova)
cat("\nModèle retenu :", deparse(formula(rda_final)), "\n")
print(rda_test)
print(rda_axes)
print(rda_margin)
cat(sprintf("R² = %.3f | R² ajusté = %.3f\n",
            RsquareAdj(rda_final)$r.squared, RsquareAdj(rda_final)$adj.r.squared))

titre("11. Utilisation (H3)")
print(table(utilisation$Utilisation))
print(res_util, digits = 3, row.names = FALSE)
cat("\nFriches :\n")
print(filter(df_util, Utilisation == "Friche"), digits = 3, row.names = FALSE)

titre("12. Sensibilités")
cat(sprintf("Soubey inclus : richesse moyenne 2025 = %.2f, Wilcoxon p = %.2e\n",
            mean(rs_sens), w_sens$p.value))
print(cwm_sens, digits = 3, row.names = FALSE)
cat(sprintf("\nNiveau objet (n = %d) :\n", nrow(par_objet)))
afficher_niveau_objet()
cat("\nPrécision des coordonnées 2000 (m) :\n")
afficher_precision()
cat("\nDates :\n")
afficher_dates()
cat(sprintf("Écart (jours) : médiane %g, de %g à %g\n",
            median(ecart$Ecart), min(ecart$Ecart), max(ecart$Ecart)))
afficher_ecart()

sink()
cat("\nRésumé écrit dans", fichier_resume, "\n")


# ======================================================================
# 14. SESSION R (packages et versions)
# ======================================================================
# Nécessite le package sessioninfo : install.packages("sessioninfo")
sessioninfo::session_info()
