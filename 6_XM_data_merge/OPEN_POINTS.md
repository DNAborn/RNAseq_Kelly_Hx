# Manuscript figures: Stand und offene Punkte

Arbeitsnotizen zu `Manuscript_Figures.Rmd`. Stand: 4. Dezember 2026, nach den
Sitzungen vom 3. und 4. Dezember (Workstation CT 136). Neueste Einträge oben in
jedem Abschnitt.

## Was am 3. und 4. Dezember passiert ist

### Gen-Listen: CUT&RUN-Filter
- Neue Listen in `gene_lists/`: nur Gene mit HIF1B-(ARNT-)CUT&RUN-Peak im
  Umkreis von 100 kb. Zuordnung:
  - `HIF1A_unique_genes_100kb` = HIF1A up (142)
  - `HIF2A_unique_genes_100kb` = HIF2A up (516)
  - `HIF1A_down_unique_genes_100kb` = HIF1A down (12)
  - `HIF2A_GroupIII_unique_genes_100kb` = HIF2A down (126)
  - `HIF1A_HIF2A_unique_genes_100kb` und `HIF1A_down_HIF2A_GroupIII_shared_100kb`
    sind nur die Überschneidungen (23 bzw. 1 Gen) und werden nicht gebraucht.
  - „unique“ heißt nur „jeder Name einmal“, nicht „exklusiv“.
- Die Dateien enthalten keine Zahlen; log2FC, Interaktionsterm und baseMean
  kommen aus den vollen Listen. Jedes gefilterte Gen steht auf seiner vollen
  Liste (wird beim Knitten geprüft).
- 772 statt 2262 Gene. Schalter `use_cutrun` im Chunk `load_data`;
  `FALSE` = Stand von Commit `d608ac3` (volle Listen).
- Kernaussagen bleiben und werden schärfer (HIF2A down: 46 % harmful;
  HIF2A-Stabilisierung 136 : 55 günstig).

### Figure 0 (Übersicht, Sankey)
- Achsen: Hypoxie-Antwort → HIF-Ziel → CUT&RUN → Zelllinien-Kontext → Überleben.
- 2262 Gene laufen in die CUT&RUN-Achse, 1490 ohne Peak enden dort.
- HIF1B-Peak-Kästchen hellblau, protective grün, harmful rot, fett.
- Farbe der Bänder = HIF-Ziel laut **voller** Listen.
- Platzierung: in der Besprechung zu entscheiden (steht vor Figure 1).

### Figure 1 (Heatmap)
- 1000 Zeilen: alle 294 Kelly-spezifischen und 467 shared CUT&RUN-Gene,
  aufgefüllt mit den 239 besten SK/SH-spezifischen Genen (ganzes Transkriptom,
  kein CUT&RUN für SK-N-AS / SH-SY5Y).
- „shared“ jetzt orange (vorher grau, war von Kelly-lila kaum zu trennen).
- Sechs Beispielgene, von Hand gewählt: WT1, ARHGEF28, EPO, CA9, H19, HIF1A.
  Ein Kelly-spezifisches, runterreguliertes HIF1A-Gen gibt es nach dem Filter
  nicht.

### Figure 2 (Überleben)
- Variante „sechs Gruppen“ entfernt.
- Zwei Varianten zum Vergleich: **A+B** (Wasserfall) und **A+C** (Anteile
  gegen Hintergrund). A ist breiter.
- In A stehen die HIF1A+HIF2A-Gene als lila Zahlen; A zählt jedes Gen einmal,
  C zählt Gene auf zwei Listen doppelt.
- Stern in C neu definiert: Ist die **Aufteilung** protective : harmful gegen
  den Hintergrund verschoben (`p_split`)? Nur HIF2A up (Richtung protektiv)
  und HIF2A down (Richtung harmful) sind signifikant. Der alte Test (jede Seite
  gegen Gruppengröße × Hintergrundanteil) steht weiter in der Tabelle.

### Figure 3 (UMAP)
- Letztes Panel: Top 3 Kandidaten je Cluster, Punkte nach baseMean gefärbt.

### Figure 4 (Cluster, A4)
- Blöcke für die CUT&RUN-Listen: **1+4** (HIF2A up, protektiv), **2** (HIF1A,
  Hypoxie/Glykolyse), **5** (HIF2A up, schädlich), **6** (runter, schädlich,
  MYC/E2F). Cluster 3 und 7 im Anhang.
- Cluster-Nummern gelten nur für genau dieses Gen-Set (Leiden mit festem Seed).
- Fingerprint zeigt die häufigste Kategorie („98 % down“, „99 % HIF1A“).
- Schrift und Punkte größer, einheitliche Achsen (x −2 bis 2,5; y −4 bis 10;
  Ausreißer mit Pfeil am Rand).

### Figure 5 (klinische Lesart)
- A: Bilanz günstig / ungünstig je HIF. B: Scatter der HIF2A-Gene.
- C neu (statt Hallmark-Punktdiagramm): vier Beispielgene, je eins pro
  Quadrant (automatisch, höchster Kandidaten-Score): ARHGEF6, MTHFD1, ADM, CD44.
  Oben Expression in allen Linien, unten Überleben der 478 Tumoren
  (Median-Split, log-rank). Gen-Beschreibung aus NCBI gene_info.

### Figure 6 und 7 (Primärtumoren, neu)
Siehe Abschnitt „Erklärungen“ unten.
- Figure 6 (relativ): Hochregulierte Gene tragen auch im Tumor ein
  Hypoxie-Signal (r = 0,71 mit Hallmark-Hypoxie). Runterregulierte Gene messen
  im Tumor Proliferation. Hypoxie-Niveau an sich nicht prognostisch; HIF2A-
  Programm protektiv (HR 0,51), größtenteils über MYCN.
- Figure 7 (absolut): Kein Tumor erreicht hypoxisches Kelly. Mit den
  hochregulierten Genen liegen die Tumoren sogar unter normoxischem Kelly
  (unplausibel als Sauerstoff-Aussage, eher Gewebe/Zellzustand). Absolute
  Einordnung ist nicht belastbar.

### Technisches
- Workstation: Repo `/data/charite/RNAseq_Kelly_Hx`, DESeq2-Objekte in
  `/data/charite/kelly_data`. Knitten aus dem Terminal:
  `RSTUDIO_PANDOC=/opt/quarto/bin/tools/x86_64 Rscript -e 'rmarkdown::render("Manuscript_Figures.Rmd", output_file="Manuscript_Figures.md")'`
  (im Ordner `6_XM_data_merge`).
- Git-Identität lokal im Repo gesetzt (`user.name`, `user.email`); SSH-Schlüssel
  `gh_kelly` war schon eingerichtet.
- Neue Cache-Dateien in `cache/` (nicht im Git): `tumour_log2.rds`,
  `ensembl_tx_length.rds` (Transkriptlängen von Ensembl), `tumour_position.rds`,
  `h.all.v2024.1.Hs.symbols.gmt` (MSigDB Hallmark).
- `primary_nb_microarra_Counts_4v1.xlsx` (230 MB) liegt in `6_XM_data_merge/`,
  steht in `.gitignore`.
- `manuscript_gene_scores.xlsx` enthält jetzt nur die 772 CUT&RUN-Gene;
  Spalten umbenannt (`in_heatmap_fig1`, `named_fig1`, `in_heatmap_variant`,
  `named_variant`).

## Erklärungen zu Figure 6 (Fragen vom 4. Dezember)

**Was ist der Score („mean z“)?** Kein Korrelationsscore und kein Fit. Für
jedes Gen wird die log2-Intensität über die 478 Tumoren z-transformiert: Wie
viele Standardabweichungen liegt ein Tumor über oder unter dem Mittelwert
dieses Gens in der Kohorte? Der Score eines Tumors für ein Gen-Set ist der
Mittelwert dieser z-Werte über alle Gene des Sets. Positiv = das Set ist in
diesem Tumor höher als im durchschnittlichen Tumor.

**Was sind die Listen?**
- *HIF1A induced* (104 Gene auf dem Array): Gene nur auf der HIF1A-up-Liste
  (CUT&RUN-gefiltert). Gene auf beiden up-Listen sind nicht dabei.
- *HIF2A induced* (401): analog, nur HIF2A-up-Liste.
- *repressed* (125): alle Gene auf einer der beiden down-Listen (HIF1A, HIF2A
  oder beide), CUT&RUN-gefiltert.
- *Hallmark hypoxia* (153) und *proliferation* (310, E2F + G2M): MSigDB-Sets
  ohne jedes Gen der vier vollen Listen, also unabhängig von unserer Auswahl.
- *MYCN expression*: z-Wert von MYCN selbst.
Steht jetzt auch in der Tabelle über der Abbildung und als Bildunterschrift.

**Welche Werte werden verglichen?** Nur Tumordaten (Microarray). Die
Zelllinien definieren nur, welche Gene in welchem Set sind. Es werden weder
baseMeans noch die Hypoxie-Antwort aus Kelly verwendet.

**Panel A:** Pearson-Korrelation der Scores zwischen den Sets über die 478
Tumoren.

**Panel B:** MYCN-Status aus der klinischen Tabelle (`metadata_nb.csv`):
amplifiziert (69) gegen nicht amplifiziert (408; „gain“ zählt als nicht
amplifiziert; 1 Tumor ohne Angabe). Boxplots der Scores, Wilcoxon-Test.

**Panel C:** Cox-Modell für das Gesamtüberleben. Ereignis = Tod durch die
Erkrankung (`death_of_disease == "deceased"`, 91 Ereignisse), alle anderen
zensiert zum letzten Follow-up. Der Score wird standardisiert, die Hazard Ratio
gilt also pro Standardabweichung. Zwei Modelle: Score allein und Score + MYCN-
Amplifikation. Punkte = HR, Striche = 95-%-Konfidenzintervall.

## Offene Fragen an Simon (nie beantwortet)

1. **Hypoxie-Protokolle:** Waren die Hypoxie-Bedingungen (O₂, Dauer) in den
   SK-N-AS/SH-SY5Y-Experimenten und den Kelly-Experimenten gleich? Der
   Interaktionsterm hebt Linie und Datensatz auf, aber nicht einen Unterschied
   im Protokoll.
2. **Farben der KO-Spalten vs. HIF-Streifen** (Figure 1): HIF1A-KO ist blau,
   HIF2A-KO grün, der HIF-Streifen aber rot/türkis. Ist das so gewollt?
3. **HR-Kohorte:** Stammen die Hazard Ratios im Master Table
   (`HR_genes_Microarray.xlsx`, „high-risk cohort“) aus denselben 478 Tumoren,
   die wir für Figure 5C, 6 und 7 verwenden? Die 478 umfassen alle Stadien.
   Wie viele Patienten hat die HR-Kohorte?
4. **Figure 0, „survival weg“:** Ich habe das Kästchen „no survival data“ in
   „no data“ umbenannt. War stattdessen die Achsenbeschriftung „survival“
   gemeint?
5. **Literatur zu HIF2A im Neuroblastom** für die Diskussion (HIF2A als Treiber
   vs. als tumorsuppressiv/differenzierungsfördernd): soll ich gezielt
   recherchieren?
6. **Commit und Push:** mehrfach gefragt; Stand vom 3./4. Dezember ist noch
   nicht committet.

## Offene Entscheidungen

- Figure 0: wohin (Besprechung)?
- Figure 2: Variante A+B oder A+C?
- Figure 4: Hallmark-Überschrift „KRAS signaling up“ für Block 1+4 ist schwach
  - behalten oder lieber den besten GO-Term als Überschrift?
- Figure 5C: automatisch gewählte Gene behalten (ARHGEF6, MTHFD1, ADM, CD44)
  oder bekanntere von Hand wählen?
- Figure 5 insgesamt noch nicht gemeinsam besprochen.
- Kleinkram Figure 0: Labels „HIF1A+HIF2A 60“ und „not classified 11“ ragen
  aus ihren dünnen Kästchen.

## Nächste Fragestellung (4. Dezember)

**These: Kelly ist eine besonders maligne Linie. Stimmt das, warum, und lässt
sich Malignität als Gen-Signatur fassen - unabhängig von der Hypoxie-Antwort?**
Noch nicht bearbeitet; Ideen in der Antwort vom 4. Dezember.
