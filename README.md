# Reprogramación metabólica mitocondrial asociada a la quimiorresistencia en cáncer de ovario
### Un mapa multi-ómico de los transportadores SLC25A

Código y datos de soporte de la tesis de Magíster en Bioquímica y Bioinformática de
**Francisco Ninel Tapia Belmonte**, Universidad de Concepción (2026). Profesor guía: Dr. Alexis Salas Burgos.

Este repositorio acompaña el material suplementario de la tesis y reúne los scripts,
notebooks y tablas de resultados usados para el análisis proteómico y metabolómico
comparativo entre las líneas celulares de cáncer de ovario **SK-OV-3** (fenotipo
resistente/lipídico) y **OVCAR-3** (fenotipo sensible/glicolítico).

> **English summary.** This repository contains the analysis code and result tables
> supporting the Master's thesis *"Mitochondrial metabolic reprogramming associated
> with chemoresistance in ovarian cancer: a multi-omic map of SLC25A transporters"*
> (Universidad de Concepción, 2026). It covers differential abundance analysis
> (proteomics and metabolomics), functional enrichment (GSEA and multiGSEA), and
> multi-omic network integration (MCIA) for the SK-OV-3 vs. OVCAR-3 comparison
> described in the thesis. See folder descriptions below (in Spanish, matching the
> thesis language); file and column names are self-explanatory for non-Spanish readers.

---

## Estructura del repositorio

```
01_proteomica/
├── 01_abundancia_diferencial/     Análisis de abundancia diferencial (proteoDA + limma)
└── 02_notebooks_anotacion_funcional/  Anotación funcional y perfil de la familia SLC25A

02_metabolomica/
└── 01_abundancia_diferencial/     Análisis de abundancia diferencial de metabolitos

03_enriquecimiento_funcional/
├── GSEA_proteomico/               GSEA (gseapy) sobre el proteoma diferencial
└── multiGSEA_integrado/           Enriquecimiento integrado proteoma + metaboloma

04_integracion_multiomica_redes/   MCIA y red de correlación proteína-metabolito (OmicsAnalyst)

05_correlacion_clustering_hubs/    Clustering de los hubs metabólicos y sus proteínas asociadas
```

## Descripción por carpeta

**01_proteomica/01_abundancia_diferencial** — Identificación proteica (MaxQuant, no incluido
aquí) procesada con el paquete [`proteoDA`](https://github.com/wombat-p/proteoDA) y `limma`:
filtrado de integridad (proporción mínima de datos presentes = 0.66), normalización
cycloess, diseño `~ 0 + grupo` y contraste SK-OV-3 vs. OVCAR-3 (BH p-adj ≤ 0.05,
|log2FC| ≥ 1). Incluye la matriz de intensidades de entrada, la tabla completa de
resultados (3.966 proteínas), el resumen de significancia, los reportes de
normalización/control de calidad y los gráficos estáticos (volcano, MD, histograma de
p-valores).

**01_proteomica/02_notebooks_anotacion_funcional** — Notebooks de Python usados para
anotar funcionalmente los transportadores SLC25A detectados y generar el perfil de
abundancia de la familia completa (base de la Figura 7 de la tesis).

**02_metabolomica/01_abundancia_diferencial** — Mismo flujo metodológico que el análisis
proteómico, aplicado a la matriz de intensidades metabolómicas (UHPLC-HR-QTOF-MS): BH
p-adj ≤ 0.05, |log2FC| ≥ 1. De 32 metabolitos identificados, 23 mostraron diferencias de
abundancia significativas. El script de análisis específico para esta etapa no se
conservó como archivo independiente (ver nota de reproducibilidad); se incluye la matriz
de entrada, la tabla completa de resultados, el resumen de significancia y los gráficos
estáticos.

**03_enriquecimiento_funcional/GSEA_proteomico** — Resultados completos de Gene Set
Enrichment Analysis (`gseapy`, modo *prerank*) contra KEGG, Reactome, WikiPathways,
BioPlanet, MSigDB Hallmark y GO — base de la Figura 6 (dotplot).

**03_enriquecimiento_funcional/multiGSEA_integrado** — Scripts en R y tabla de resultados
del enriquecimiento integrado (paquete `multiGSEA`), que combina la significancia
proteómica y metabolómica por vía biológica.

**04_integracion_multiomica_redes** — Tablas de nodos y módulos de la red de correlación
proteína-metabolito (Análisis de Co-inercia Múltiple, plataforma OmicsAnalyst), gráficos
de control de calidad de la integración (PCA, densidad), y el notebook usado para
preparar los archivos de entrada por módulo.

**05_correlacion_clustering_hubs** — Notebook que genera los mapas de calor de correlación
entre los hubs metabólicos centrales (Carnitina, Glutatión, N-formil-L-metionina,
2-Aminoadenosina) y sus proteínas asociadas, incluyendo el mapeo de identificadores
UniProt/KEGG.

## Nota sobre reproducibilidad

El script `proteoDA_analysis.R` (proteómica) fue **reconstruido** a partir del
historial de comandos de RStudio, ya que el script original de esa etapa específica no
se conservó como archivo independiente. Los parámetros usados en la reconstrucción
fueron verificados contra los archivos de resultados ya generados (`DA_summary.csv`,
tablas de resultados, reportes de normalización/QC) para asegurar que sean consistentes
con lo reportado en la tesis. El script equivalente para la etapa de abundancia
diferencial metabolómica tampoco se conservó y no fue reconstruido, para evitar publicar
una versión no verificada; solo se incluyen las tablas de entrada y salida ya validadas.
El resto de los scripts y notebooks corresponde al código efectivamente utilizado,
incluyendo `multigsea2.R`, cuya versión aquí incluida fue re-ejecutada por el autor
usando la matriz de abundancia diferencial metabolómica correcta
(`mixOmics/02_DA_results/per_contrast_results/SKOV_3vsOVCAR_3.csv`), corrigiendo un
archivo de entrada obsoleto usado en una versión previa.

## Datos crudos

Los espectros de masas (proteómica DDA) y los datos crudos de LC-MS (metabolómica) no
están incluidos en este repositorio. [Agregar aquí el número de acceso del repositorio
correspondiente — p. ej. PRIDE/ProteomeXchange para proteómica, MetaboLights o
Metabolomics Workbench para metabolómica — si los datos fueron depositados.]

## Cómo citar

Tapia Belmonte, F. N. (2026). *Reprogramación metabólica mitocondrial asociada a la
quimiorresistencia en cáncer de ovario: un mapa multi-ómico de los transportadores
SLC25A* [Tesis de Magíster, Universidad de Concepción].
