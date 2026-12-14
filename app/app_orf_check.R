# =============================================================================
#  app/app_orf_check.R  -  Interactive reading-frame check (R / Shiny)
# =============================================================================
#  Same logic as scripts/05_check_reading_frame.R:
#   - internal stop codons in frames +1, +2, +3 with each taxon's mitochondrial
#     genetic code (from 04b_taxid2mitocode_ncbi.R / 03_get_lineages.sh), or one code
#     for all sequences if no taxonomy file is given
#   - one open frame -> that frame; several -> the dataset's majority frame;
#     stops in all frames -> flagged
#  and shows figures, a codon-by-codon scheme and downloads (coi12 + report).
#
#  Run (from the repository root, in RStudio or a terminal):
#     Rscript -e 'shiny::runApp("app/app_orf_check.R")'
#  Packages: shiny, bslib, DT, Biostrings (all in envs/orf_check.yml + shiny/bslib/DT)
#
#  Inputs: FASTA with clean headers ">accession_taxid" (02_clean_headers.sh),
#  optionally taxid_mitocode.tsv (04) and/or taxid_lineage.tsv (03).
# =============================================================================


# -----------------------------------------------------------------------------
# PASO 0. Librerías
# -----------------------------------------------------------------------------
suppressMessages({
  library(shiny)
  library(bslib)        # tema visual
  library(DT)           # tablas interactivas
  library(Biostrings)   # leer FASTA y traducir
})
options(shiny.maxRequestSize = 1000 * 1024^2)   # permite subir hasta 1 GB



# -----------------------------------------------------------------------------
# PASO 1. Constantes
# -----------------------------------------------------------------------------
genetic_codes <- c(                                    # tablas del NCBI
  "5 · Mitocondrial de invertebrados (Calanoida, artrópodos)" = 5,
  "2 · Mitocondrial de vertebrados"                          = 2,
  "4 · Mitocondrial de mohos, protozoos y celentéreos"       = 4,
  "1 · Estándar (nuclear)"                                   = 1
)
col_frame  <- c("1" = "#E69F00", "2" = "#0072B2", "3" = "#009E73")
col_reason <- c(unique = "#0072B2", tie_majority = "#56B4E9", tie_first = "#E69F00",
                flagged = "#D55E00", too_short = "grey60")


# -----------------------------------------------------------------------------
# PASO 2. Leer secuencias (FASTA o el CSV del proyecto)
# -----------------------------------------------------------------------------
read_sequences <- function(path) {
  if (substr(readLines(path, n = 1), 1, 1) == ">") {
    s <- readDNAStringSet(path)
  } else {
    tab <- read.csv(path, header = FALSE, colClasses = "character",
                    col.names = c("taxid", "seq", "accession", "scientific_name"))
    s <- DNAStringSet(tab$seq)
    names(s) <- paste0(tab$accession, ";", tab$scientific_name)
  }
  DNAStringSet(gsub("-", "", toupper(as.character(s))))
}

# taxid from ">accession_taxid" (optionally followed by " rc", cutadapt --rc)
taxid_of <- function(x) {
  m <- regmatches(x, regexec("_(\\d+)(\\s+rc)?\\s*$", x))
  as.numeric(vapply(m, function(v) if (length(v)) v[2] else NA_character_, ""))
}

# Per-sequence genetic code: NCBI table (04) > lineage rule (03) > default
lineage_code <- function(kingdom, phylum, class) {
  ifelse(class %in% c("Ascidiacea", "Thaliacea"), 13L,
  ifelse(class %in% c("Leptocardii", "Appendicularia"), 5L,
  ifelse(phylum %in% "Chordata", 2L,
  ifelse(class %in% "Saccharomycetes", 3L,
  ifelse(phylum %in% c("Rhodophyta", "Cnidaria", "Porifera", "Ctenophora", "Placozoa",
                       "Apicomplexa") | kingdom %in% "Fungi", 4L,
  ifelse(kingdom %in% "Viridiplantae" | phylum %in% c("Oomycota", "Bacillariophyta") |
         class %in% c("Phaeophyceae", "Chrysophyceae"), 1L,
  ifelse(phylum %in% c("Echinodermata", "Platyhelminthes"), 9L,
  ifelse(class %in% "Pterobranchia", 24L, 5L))))))))
}
read_two_cols <- function(path) {
  x <- read.delim(path, header = FALSE, colClasses = "character", quote = "")
  x$V1 <- as.numeric(sub("^(\\d+).*$", "\\1", x$V1))
  x[!is.na(x$V1), ]
}
codes_for <- function(taxids, default, mitocode_path = NULL, lineage_path = NULL) {
  code <- rep(NA_integer_, length(taxids))
  if (!is.null(mitocode_path)) {
    t <- read_two_cols(mitocode_path)
    code <- as.integer(t$V2[match(taxids, t$V1)])
  }
  if (!is.null(lineage_path)) {
    t <- read_two_cols(lineage_path)
    parts <- strsplit(t$V2, ";", fixed = TRUE)
    g <- function(i) vapply(parts, function(p) if (length(p) >= i && nzchar(p[i])) p[i] else NA_character_, "")
    lc <- lineage_code(g(1), g(2), g(3))
    miss <- is.na(code)
    code[miss] <- lc[match(taxids[miss], t$V1)]
  }
  code[is.na(code)] <- default
  code
}


# -----------------------------------------------------------------------------
# PASO 3. Selección de ORF (misma lógica que orf_seleccion_coi12.R)
# -----------------------------------------------------------------------------
translate_frame <- function(seqs, frame, gcode) {
  n_cod <- pmax((width(seqs) - frame) %/% 3, 0)
  sub <- subseq(seqs, start = frame + 1, width = n_cod * 3)
  suppressWarnings(translate(sub, genetic.code = gcode,
                             if.fuzzy.codon = "X", no.init.codon = TRUE))
}

select_orf <- function(seqs, codes, min_length = 9, keep_ambiguous = FALSE,
                       progress = NULL) {
  ev    <- width(seqs) >= min_length
  stops <- matrix(NA_integer_, length(seqs), 3)

  # 3a. Internal stops in the 3 frames, one genetic code at a time
  for (cd in unique(codes[ev])) {
    idx   <- which(ev & codes == cd)
    gcode <- getGeneticCode(as.character(cd))
    for (f in 0:2) {
      if (!is.null(progress)) progress(f + 1)
      p <- translate_frame(seqs[idx], f, gcode)
      stops[idx, f + 1] <- vcountPattern("*", subseq(p, 1, width = pmax(width(p) - 1, 0)))
    }
  }
  st <- stops[ev, , drop = FALSE]

  # 3b. Majority frame (only sequences with exactly one open frame)
  n_open   <- rowSums(st == 0)
  uniq     <- max.col(st == 0, ties.method = "first")[n_open == 1]
  majority <- if (length(uniq)) as.integer(names(which.max(table(uniq)))) else 2L

  # 3c. Decision
  frame  <- integer(nrow(st)); reason <- character(nrow(st))
  easy   <- n_open == 1
  frame[easy] <- max.col(st[easy, , drop = FALSE] == 0); reason[easy] <- "unique"
  tie    <- n_open > 1 & st[, majority] == 0
  frame[tie]  <- majority; reason[tie] <- "tie_majority"
  tf     <- n_open > 1 & !tie
  frame[tf]   <- max.col(st[tf, , drop = FALSE] == 0, ties.method = "first"); reason[tf] <- "tie_first"
  fl     <- n_open == 0
  frame[fl]   <- max.col(-st[fl, , drop = FALSE], ties.method = "first"); reason[fl] <- "flagged"

  # 3d. Report
  rep <- data.frame(id = names(seqs), length = width(seqs), mitocode = codes,
                    frame = NA_integer_, reason = "too_short",
                    stops_f1 = stops[, 1], stops_f2 = stops[, 2], stops_f3 = stops[, 3])
  rep$frame[ev] <- frame; rep$reason[ev] <- reason
  rep$kept <- rep$reason %in% c("unique", "tie_majority", "tie_first") |
              (keep_ambiguous & rep$reason == "flagged")

  # 3e. coi12 from the chosen frame: "(..)." drops the 3rd base of every codon
  k     <- which(rep$kept)
  coi12 <- gsub("(..).", "\\1", substring(as.character(seqs[k]), rep$frame[k]), perl = TRUE)
  names(coi12) <- rep$id[k]

  list(report = rep, coi12 = coi12, majority = majority)
}


# -----------------------------------------------------------------------------
# PASO 4. Esquema codón a codón (HTML)
# -----------------------------------------------------------------------------
codon_html <- function(name, seq, frame, table, n = 90) {
  gcode <- getGeneticCode(as.character(table))
  b <- strsplit(substr(seq, 1, n), "")[[1]]
  pos_col <- c("#0072B2", "#56B4E9", "#F0E442")
  cells <- vapply(seq_along(b), function(i) {
    if (i < frame) {
      sty <- "background:#ddd;color:#555;text-decoration:line-through"
      gap <- ""
    } else {
      k   <- (i - frame) %% 3
      sty <- sprintf("background:%s;color:%s;text-decoration:%s", pos_col[k + 1],
                     ifelse(k == 2, "#000", "#fff"), ifelse(k == 2, "line-through", "none"))
      gap <- ifelse(k == 0, "margin-left:4px;", "")
    }
    sprintf("<wbr><span style='%s;%stext-decoration-color:red;text-decoration-thickness:2px;padding:2px 3px;font-family:monospace;font-weight:bold;border-radius:2px'>%s</span>",
            sty, gap, b[i])
  }, "")
  prots <- vapply(0:2, function(f) {
    p <- substr(as.character(translate_frame(DNAStringSet(seq), f, gcode)), 1, n %/% 3)
    p <- gsub("\\*", "<span style='color:red;font-weight:bold'>*</span>", p)
    sprintf("<div style='font-family:monospace'><b>+%d</b>&nbsp; %s%s</div>", f + 1, p,
            ifelse(f + 1 == frame, " <b style='color:#0072B2'>← elegido</b>", ""))
  }, "")
  coi12 <- gsub("(..).", "\\1", substring(seq, frame), perl = TRUE)
  HTML(sprintf(
    "<div style='line-height:2.1;word-break:break-all'><b>%s</b> — marco elegido <b>+%d</b> (primeras %d pb de %d)<br>%s<br><small>
     <span style='background:#0072B2;color:#fff;padding:1px 5px'>1ª</span>
     <span style='background:#56B4E9;color:#fff;padding:1px 5px'>2ª</span>
     <span style='background:#F0E442;padding:1px 5px'>3ª (se elimina)</span>
     <span style='background:#ddd;padding:1px 5px'>fuera de marco</span></small><br><br>
     <b>Traducción de los 3 marcos</b>%s<br><b>coi12:</b> <code>%s…</code></div>",
    name, frame, min(n, nchar(seq)), nchar(seq), paste(cells, collapse = ""),
    paste(prots, collapse = ""), substr(coi12, 1, 60)))
}


# -----------------------------------------------------------------------------
# PASO 5. Interfaz (UI)
# -----------------------------------------------------------------------------
ui <- page_sidebar(
  title = "🧬 Selección del marco de lectura y coi12",
  theme = bs_theme(bootswatch = "flatly"),

  # ---- Barra lateral: entradas ----
  sidebar = sidebar(width = 360,
    radioButtons("source", "Secuencias",
                 c("Subir FASTA (cabeceras >accession_taxid)" = "upload",
                   "Pegar secuencias" = "paste")),
    conditionalPanel("input.source == 'upload'",
      fileInput("upload", "FASTA (salida de 02_clean_headers.sh)")),
    conditionalPanel("input.source == 'paste'",
      textAreaInput("pasted", "Secuencias en FASTA", rows = 6, placeholder = ">AB000119_37099\nACGT...")),
    h6("Código genético por taxón (opcional)"),
    fileInput("mito", "taxid_mitocode.tsv (04, códigos NCBI)"),
    fileInput("lin",  "taxid_lineage.tsv (03, regla por linaje)"),
    selectInput("code", "Código por defecto (sin taxonomía)", genetic_codes),
    sliderInput("min_len", "Longitud mínima (pb) para evaluar", 3, 300, 9),
    checkboxInput("keep_amb", "Conservar secuencias con stops en los 3 marcos"),
    actionButton("run", "▶ Analizar", class = "btn-primary"),
    hr(),
    downloadButton("dl_fasta", "Descargar coi12 (FASTA)"),
    downloadButton("dl_report", "Descargar informe (TSV)")
  ),

  # ---- Panel principal: resultados ----
  navset_card_tab(
    nav_panel("Resumen",
      layout_columns(col_widths = c(5, 7),
        card(card_header("Resultado"), uiOutput("summary")),
        card(card_header("Marco elegido"), plotOutput("p_frames", height = 280))),
      layout_columns(col_widths = c(6, 6),
        card(card_header("Motivo de la decisión"), plotOutput("p_reasons", height = 280)),
        card(card_header("Stops internos por marco"), plotOutput("p_stops", height = 280)))),
    nav_panel("Esquema codón a codón",
      selectInput("seq_pick", "Secuencia (primero las que NO están en el marco mayoritario)",
                  choices = NULL, width = "100%"),
      uiOutput("scheme")),
    nav_panel("Informe", DTOutput("table")),
    nav_panel("Cómo funciona", markdown("
## ¿Cómo decide el marco?
1. **Traduce los 3 marcos** con el código genético elegido (por defecto tabla 5;
   [códigos del NCBI](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)).
2. **Cuenta los codones stop internos.** En el marco correcto, un fragmento interno de COI no tiene stops.
3. **Decide:** un solo marco limpio → ese; varios → el **mayoritario** del conjunto (o el ORF más largo);
   stops en los 3 → se excluye (posible **NUMT**, [Song et al. 2008](https://doi.org/10.1073/pnas.0803076105)).
4. **Genera coi12** quitando la 3ª posición de cada codón desde ese marco.

## Referencias
- Leray et al. (2013) *Front. Zool.* 10:34. [doi](https://doi.org/10.1186/1742-9994-10-34)
- Leray et al. (2022) *Environmental DNA* 4:894–907 (MIDORI2). [doi](https://doi.org/10.1002/edn3.303)
- Pagès et al. Biostrings (Bioconductor). [web](https://bioconductor.org/packages/Biostrings)
- Nugent et al. (2020) *Genome* 63:291, paquete *coil*. [GitHub](https://github.com/CNuge/coil)
- Wickham (2021) *Mastering Shiny*. [libro gratis](https://mastering-shiny.org)
"))
  )
)


# -----------------------------------------------------------------------------
# PASO 6. Lógica del servidor
# -----------------------------------------------------------------------------
server <- function(input, output, session) {

  # 6a. Análisis: se ejecuta al pulsar "Analizar"
  res <- eventReactive(input$run, {
    path <- switch(input$source,
      upload = { req(input$upload); input$upload$datapath },
      paste  = { req(nzchar(input$pasted)); f <- tempfile(fileext = ".fasta")
                 txt <- input$pasted
                 if (!startsWith(trimws(txt), ">")) txt <- paste0(">secuencia_1\n", txt)
                 writeLines(txt, f); f })

    withProgress(message = "Analizando…", value = 0, {
      incProgress(0.1, detail = "leyendo secuencias")
      seqs <- read_sequences(path)
      codes <- codes_for(taxid_of(names(seqs)), as.integer(input$code),
                         input$mito$datapath, input$lin$datapath)
      out  <- select_orf(seqs, codes, input$min_len, input$keep_amb,
                         progress = function(f) incProgress(0.25, detail = paste0("marco +", f)))

      out$comparison <- NULL
      out$seqs  <- seqs
      out$codes <- table(codes)
      out
    })
  })

  # 6c. Resumen
  output$summary <- renderUI({
    r <- res()$report; n <- nrow(r)
    fr <- table(factor(r$frame, 1:3))
    txt <- sprintf(
      "<ul><li><b>Secuencias leídas:</b> %s</li>
       <li><b>Conservadas:</b> %s · <b>excluidas:</b> %s</li>
       <li><b>Marco mayoritario:</b> +%d</li>
       <li><b>Fuera del marco +2:</b> %s → las que <code>Generate_coi12.sh</code> habría recortado mal</li>
       <li><b>Posibles NUMT / errores (stops en los 3 marcos):</b> %s</li>
       <li><b>Códigos genéticos aplicados:</b> %s</li></ul>",
      format(n, big.mark = ".", decimal.mark = ","), format(sum(r$kept), big.mark = ".", decimal.mark = ","),
      format(n - sum(r$kept), big.mark = ".", decimal.mark = ","), res()$majority,
      format(sum(fr[c("1", "3")]), big.mark = ".", decimal.mark = ","),
      format(sum(r$reason == "flagged"), big.mark = ".", decimal.mark = ","),
      paste0("tabla ", names(res()$codes), " (", res()$codes, ")", collapse = ", "))
    cmp <- res()$comparison
    if (!is.null(cmp))
      txt <- paste0(txt, sprintf(
        "<div class='alert alert-info'><b>Comparación con la versión 12 actual:</b><br>
         %s secuencias en común · <b>%s idénticas (%.2f %%)</b> · %s distintas</div>",
        format(cmp["comunes"], big.mark = ".", decimal.mark = ","), format(cmp["iguales"], big.mark = ".", decimal.mark = ","),
        100 * cmp["iguales"] / max(cmp["comunes"], 1),
        format(cmp["comunes"] - cmp["iguales"], big.mark = ".", decimal.mark = ",")))
    HTML(txt)
  })

  # 6d. Gráficos (R base, sin dependencias extra)
  output$p_frames <- renderPlot({
    fr <- table(factor(res()$report$frame, 1:3))
    bp <- barplot(fr, names.arg = paste0("+", 1:3), col = col_frame, border = NA,
                  ylim = c(0, max(fr, 1) * 1.25), ylab = "Nº de secuencias", las = 1)
    text(bp, fr, sprintf("%d\n(%.1f%%)", fr, 100 * fr / max(sum(fr), 1)), pos = 3, cex = 0.9)
  })
  output$p_reasons <- renderPlot({
    rs <- sort(table(res()$report$reason))
    par(mar = c(4, 13, 1, 4))
    bp <- barplot(rs, horiz = TRUE, las = 1, col = col_reason[names(rs)], border = NA,
                  xlim = c(0, max(rs) * 1.25), xlab = "Nº de secuencias", cex.names = 0.85)
    text(rs, bp, rs, pos = 4, cex = 0.9)
  })
  output$p_stops <- renderPlot({
    r <- res()$report
    boxplot(r[, c("stops_f1", "stops_f2", "stops_f3")], names = paste0("+", 1:3),
            col = col_frame, ylab = "Nº de stops internos", las = 1, outcex = 0.5)
  })

  # 6e. Desplegable del esquema y esquema
  observeEvent(res(), {
    r  <- res()$report[!is.na(res()$report$frame), ]
    ids <- r$id[order(r$frame == res()$majority)]
    updateSelectInput(session, "seq_pick", choices = head(ids, 2000), selected = ids[1])
  })
  output$scheme <- renderUI({
    req(input$seq_pick)
    r <- res()$report[res()$report$id == input$seq_pick, ][1, ]
    codon_html(r$id, as.character(res()$seqs[[r$id]]), r$frame, r$mitocode)
  })

  # 6f. Tabla
  output$table <- renderDT(datatable(head(res()$report, 5000), filter = "top",
                                     options = list(pageLength = 15, scrollX = TRUE)))

  # 6g. Descargas
  output$dl_fasta <- downloadHandler(
    filename = function() "coi12_orf.fasta",
    content  = function(file) writeLines(paste0(">", names(res()$coi12), "\n", res()$coi12), file))
  output$dl_report <- downloadHandler(
    filename = function() "orf_report.tsv",
    content  = function(file) write.table(res()$report, file, sep = "\t",
                                          quote = FALSE, row.names = FALSE))
}


# -----------------------------------------------------------------------------
# PASO 7. Lanzar la app
# -----------------------------------------------------------------------------
shinyApp(ui, server)
