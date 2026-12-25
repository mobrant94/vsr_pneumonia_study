# Mapas da cobertura da vacina materna contra o VSR por UF. Versão nova; não altera nenhum script.
#  - Figura A: cobertura acumulada (doses de dez/2025 em diante / nascidos no mesmo período), um mapa
#  - Figura B: cobertura mensal (doses do mês / nascidos do mês), um mapa por mês
# Malha do IBGE já salva em data/malhas_ibge.rds (12_mapa_uf.R). Não baixa nada.
# Entradas: data/cobertura/cobertura_uf.csv e cobertura_uf_mes.csv (14_cobertura_vacinal_uf.R)
# Saídas: output/relatorio_sem2022/figuras/mapa_cobertura_acumulada.png e mapa_cobertura_mensal.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
for (p in c("sf", "ggrepel")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table)
library(sf)
library(ggplot2)
library(ggrepel)

dir_fig <- "output/relatorio_sem2022/figuras"
dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)
malhas <- readRDS("data/malhas_ibge.rds")
uf_sf <- malhas$uf[, c("abbrev_state")]
reg_sf <- malhas$regiao
pos <- st_coordinates(st_point_on_surface(st_geometry(uf_sf)))
pos <- data.table(uf = uf_sf$abbrev_state, x = pos[, 1], y = pos[, 2])
pequenos <- c("RN", "PB", "PE", "AL", "SE", "ES", "RJ", "SC", "DF")      # rótulos com linha de ligação
escala <- scale_fill_distiller(palette = "Blues", direction = 1, limits = c(0, 100), oob = scales::squish,
                               na.value = "grey85", name = "Cobertura (%)")

# Figura A: cobertura acumulada ------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")
mapa <- merge(uf_sf, cob, by.x = "abbrev_state", by.y = "uf", all.x = TRUE)
rot <- merge(pos, cob, by = "uf")
rot[, label := sprintf("%s\n%.0f%%", uf, cobertura)]
pA <- ggplot() +
  geom_sf(data = mapa, aes(fill = cobertura), colour = "white", linewidth = 0.2) +
  geom_sf(data = reg_sf, fill = NA, colour = "grey30", linewidth = 0.5) +
  geom_text(data = rot[!uf %in% pequenos], aes(x, y, label = label), size = 3, lineheight = 0.85,
            colour = ifelse(rot[!uf %in% pequenos]$cobertura > 60, "white", "black")) +
  geom_text_repel(data = rot[uf %in% pequenos], aes(x, y, label = label), size = 3, lineheight = 0.85,
                  nudge_x = 4, direction = "y", hjust = 0, segment.size = 0.2, segment.colour = "grey40",
                  min.segment.length = 0, seed = 1) +
  escala + coord_sf(xlim = c(-74, -28), datum = NA) + theme_void(base_size = 12) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), plot.caption = element_text(size = 8, hjust = 0)) +
  labs(title = sprintf("Cobertura da vacina materna contra o VSR, %s", cob$periodo[1]),
       caption = paste("Doses aplicadas em gestantes (SI-PNI, UF do estabelecimento) / nascidos vivos no mesmo período (SINASC).",
                       "Valores acima de 100% aparecem na cor máxima. Traço escuro: limites das regiões.", sep = "\n"))
ggsave(file.path(dir_fig, "mapa_cobertura_acumulada.png"), pA, width = 9, height = 9.5, dpi = 300, bg = "white")

# Figura B: cobertura mensal ---------------------------------------------------------------------------------
cm <- fread("data/cobertura/cobertura_uf_mes.csv")[, month := as.Date(month)][!is.na(cobertura_mes)]
cm[, mes := factor(format(month, "%m/%Y"), levels = format(sort(unique(month)), "%m/%Y"))]
mapa_m <- merge(uf_sf, cm[, .(uf, mes, cobertura_mes)], by.x = "abbrev_state", by.y = "uf")
pB <- ggplot() +
  geom_sf(data = mapa_m, aes(fill = cobertura_mes), colour = "white", linewidth = 0.1) +
  geom_sf(data = reg_sf, fill = NA, colour = "grey30", linewidth = 0.3) +
  escala + facet_wrap(~ mes, ncol = 5) + coord_sf(xlim = c(-74, -34), datum = NA) + theme_void(base_size = 12) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), strip.text = element_text(size = 11, margin = margin(b = 3)),
        plot.caption = element_text(size = 8, hjust = 0)) +
  labs(title = "Cobertura mensal da vacina materna contra o VSR, por UF",
       caption = "Doses aplicadas em gestantes no mês (SI-PNI) / nascidos vivos no mês (SINASC). Dez/2025 inclui a vacinação inicial de gestantes já elegíveis.")
ggsave(file.path(dir_fig, "mapa_cobertura_mensal.png"), pB, width = 13, height = 7.5, dpi = 300, bg = "white")

message("Mapas salvos em ", dir_fig)
