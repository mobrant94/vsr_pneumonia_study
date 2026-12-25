# Mapa do Brasil por UF com as estimativas suavizadas (BLUP) da metanálise de efeitos aleatórios
# Malha oficial do IBGE (pacote geobr, ano de 2020), baixada na primeira vez e salva em data/malhas_ibge.rds
# Cor: diferença em relação ao esperado (%); estados cujo intervalo inclui zero ficam mais claros ("ns" no rótulo);
# traço mais grosso entre as regiões
# Entrada: output/relatorio_modelos/metanalise_blup_uf.csv (11_metanalise_uf.R)
# Saída: output/relatorio_modelos/figuras/mapa_brasil_uf_<modelo>.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
for (p in c("geobr", "sf", "ggrepel")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table)
library(sf)
library(ggplot2)
library(ggrepel)

dir_out <- "output/relatorio_modelos"
modelo <- "ctl_no_trend"   # modelo mapeado (ver metanalise_blup_uf.csv para os demais)
outcomes <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia", sari_rsv = "SRAG por VSR",
              sari_flu = "SRAG por influenza (controle negativo)")

# malhas das UFs e das regiões (baixa só na primeira vez)
f <- "data/malhas_ibge.rds"
if (!file.exists(f)) {
  saveRDS(list(uf = geobr::read_state(year = 2020, showProgress = FALSE),
               regiao = geobr::read_region(year = 2020, showProgress = FALSE)), f)
}
malhas <- readRDS(f)
uf_sf <- malhas$uf[, c("abbrev_state")]
reg_sf <- malhas$regiao

# estimativas suavizadas por UF
b <- fread(file.path(dir_out, "metanalise_blup_uf.csv"))[model == modelo & outcome %in% names(outcomes)]
b[, sig := !is.na(pct_blup) & (pct_blup_hi < 0 | pct_blup_lo > 0)]
grade <- CJ(unit = uf_sf$abbrev_state, outcome = names(outcomes))   # UFs sem estimativa ficam em cinza
b <- merge(grade, b[, .(unit, outcome, pct_blup, sig)], by = c("unit", "outcome"), all.x = TRUE)
b[is.na(sig), sig := FALSE]
b[, outcome := factor(outcomes[outcome], levels = outcomes)]
b[, label := fifelse(is.na(pct_blup), unit, sprintf("%s\n%.0f%%%s", unit, pct_blup, fifelse(sig, "", " ns")))]

mapa <- merge(uf_sf, b, by.x = "abbrev_state", by.y = "unit")

# posição dos rótulos: ponto dentro de cada UF
pos <- st_coordinates(st_point_on_surface(st_geometry(uf_sf)))
pos <- data.table(unit = uf_sf$abbrev_state, x = pos[, 1], y = pos[, 2])
rot <- merge(b, pos, by = "unit")
pequenos <- c("RN", "PB", "PE", "AL", "SE", "ES", "RJ", "SC")   # rótulos com linha de ligação

p <- ggplot() +
  geom_sf(data = mapa, aes(fill = pct_blup, alpha = sig), colour = "white", linewidth = 0.2) +
  geom_sf(data = reg_sf, fill = NA, colour = "grey30", linewidth = 0.5) +
  geom_text(data = rot[!unit %in% pequenos], aes(x, y, label = label), size = 2.3, lineheight = 0.85) +
  geom_text_repel(data = rot[unit %in% pequenos], aes(x, y, label = label), size = 2.3, lineheight = 0.85,
                  nudge_x = 4, direction = "y", hjust = 0, segment.size = 0.2, segment.colour = "grey40",
                  min.segment.length = 0, seed = 1) +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0, limits = c(-70, 30),
                       oob = scales::squish, na.value = "grey85", name = "Diferença em relação ao esperado (%)") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.45), guide = "none") +
  facet_wrap(~ outcome, ncol = 2) +
  coord_sf(xlim = c(-74, -28), datum = NA) +
  theme_void(base_size = 10) +
  theme(legend.position = "bottom", legend.key.width = unit(1.5, "cm"), strip.text = element_text(size = 10, margin = margin(b = 4)),
        plot.caption = element_text(size = 7, hjust = 0)) +
  labs(caption = paste("ITS controlada (6 a 11 meses), sem tendência; estimativas suavizadas por modelo de efeitos aleatórios.",
                       "Cores claras e 'ns': intervalo inclui zero. Cinza: dados insuficientes. Traço escuro: limites das regiões.", sep = "\n"))
ggsave(file.path(dir_out, "figuras", sprintf("mapa_brasil_uf_%s.png", modelo)), p, width = 10, height = 10.5, dpi = 300, bg = "white")
message("Mapa salvo em ", file.path(dir_out, "figuras", sprintf("mapa_brasil_uf_%s.png", modelo)))
