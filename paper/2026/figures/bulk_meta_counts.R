library(tidyverse) 

meta <- data.table::fread("~/git/EiaD_build/data/2026_12_04.01_EiaD.meta.tsv.gz")

meta |> 
  group_by(Cohort, Tissue) |> 
  summarise(Count = n(), .groups = "drop") |> 
  ggplot(aes(x = Cohort, y = Count, fill = Tissue)) + 
  geom_col() +
  ggrepel::geom_text_repel(
    aes(label = Tissue, color = Tissue),
    position = position_stack(vjust = 0.5),
    direction = "y", bg.colour = 'white'
  ) +
  cowplot::theme_minimal_grid() +
  scale_fill_manual(values = c(pals::alphabet2(),pals::okabe(), pals::alphabet(), pals::trubetskoy()) |> unname()) +
  scale_color_manual(values = c(pals::alphabet2(),pals::okabe(), pals::alphabet(), pals::trubetskoy()) |> unname()) +
  theme(legend.position = 'none')


meta |> 
  filter(Cohort == 'Eye') |> 
  group_by(Tissue, study_accession) |> 
  summarise(Count = n(), .groups = "drop") |> 
  ggplot(aes(y = Tissue, x = Count, fill = study_accession)) + 
  geom_col() +
  cowplot::theme_minimal_grid() +
  scale_fill_manual(values = c(pals::alphabet2(),pals::okabe(), pals::alphabet(), pals::trubetskoy(), pals::watlington()) |> unname()) +
  scale_color_manual(values = c(pals::alphabet2(),pals::okabe(), pals::alphabet(), pals::trubetskoy(), pals::watlington()) |> unname()) +
  theme(legend.position = 'none')
