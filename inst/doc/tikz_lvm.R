## ----include=FALSE------------------------------------------------------------
# The figures are compiled with latex and dvisvgm (and the LaTeX packages
# standalone and pgf). If a test figure cannot be compiled only the code is
# shown. The figure chunks use 'exists("has_latex")' as this chunk is not run
# when the R code is extracted from the vignette.
has_latex <- tryCatch({
  lava::tikz_lvm(lava::lvm(y ~ x), file = tempfile(fileext = ".svg"))
  TRUE
}, error = function(e) FALSE)
figdir <- knitr::opts_chunk$get("fig.path")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
figdir <- normalizePath(figdir)
knitr::opts_knit$set(root.dir = figdir)
# Show the svg figures enlarged (the size is given in pt by dvisvgm)
fig <- function(file, scale = 1.5) {
  f <- file.path(figdir, file)
  svg <- readLines(f)
  i <- grep("<svg", svg)[1]
  for (a in c("width", "height")) {
    pat <- paste0(" ", a, "='([0-9.]+)pt'")
    val <- as.numeric(sub(paste0(".*", pat, ".*"), "\\1", svg[i]))
    svg[i] <- sub(pat, sprintf(" %s='%.2fpt'", a, scale * val), svg[i])
  }
  writeLines(svg, f)
  knitr::include_graphics(f)
}


## ----load, results="hide", message=FALSE, warning=FALSE-----------------------
library("lava")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# m <- lvm(c("Alive", "Illness", "Death")) |>
#   regression(Illness ~ Alive) |>
#   regression(Death ~ Illness + Alive)
# tikz_lvm(m, rows = 2, file="illnessdeath.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("illnessdeath.svg", scale=1.5)


## -----------------------------------------------------------------------------
st <- "
         Tx   Rec    AE Rec+AE   Rel Death
  Tx     FALSE  TRUE  TRUE  FALSE  TRUE  TRUE
  Rec    FALSE FALSE FALSE   TRUE  TRUE  TRUE
  AE     FALSE FALSE FALSE   TRUE  TRUE  TRUE
  Rec+AE FALSE FALSE FALSE  FALSE  TRUE  TRUE
  Rel    FALSE FALSE FALSE  FALSE FALSE FALSE
  Death  FALSE FALSE FALSE  FALSE FALSE FALSE
"
M <- as.matrix(read.table(text = st, check.names = FALSE))


## -----------------------------------------------------------------------------
m <- mat2lvm(M)
vars(m)


## -----------------------------------------------------------------------------
tikz_lvm(m, rows = 3)


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = 3, file = "msm.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("msm.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = 2, file = "rows2.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("rows2.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = list(c("Rec", "Rel"), c("Tx", "Rec+AE"), c("AE", "Death")),
#          file = "rowslist.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("rowslist.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3),
#          cols = c(1, 2, 2, 2.75, 3.5, 3.5),
#          file = "cols.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("cols.svg")


## -----------------------------------------------------------------------------
m <- mat2lvm(M, labels = c(Tx = "Treat"))
m <- edgelabels(m, Rec ~ Tx, col = "darkgreen", lwd = 2,
                value = "$\\lambda(t)$")
m <- edgelabels(m, AE ~ Tx, lty = 2, value = "$\\alpha_{12}$")
m <- edgelabels(m, to = "Rel", from = "Rec+AE", value = "$\\hat\\beta^2$")
m <- nodecolor(m, ~ Tx, value = "lightblue")
m <- nodecolor(m, ~ Death, border = "red", labcol = "darkred",
               value = "#FFDDDD")
m <- nodecolor(m, ~ Rel, shape = "ellipse", value = "gold")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3), text.size = "small", bend = 20,
#          file = "render.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("render.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, rows = c(2, 1, 3, 2, 1, 3), text.size = "small", bend = 20,
#          edge.label.side = c("above", "AE~Tx" = "swap"),
#          file = "side.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("side.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# tikz_lvm(m, text.size = "small", bend = 20,
#          rows = c(2, 1, 3, 2, 1, 3),
#          cols = c(1, 1, 1, 2, 2, 2),
#          edge.label.side = c("left", "Rel~Rec+AE" = "swap"),
#          file = "side2.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("side2.svg")


## -----------------------------------------------------------------------------
#| results: hide
#| eval: !expr exists("has_latex") && has_latex
# m <- lvm(c(y1,y2,y3)~u1, c(z1,z2,z3)~u2, u2 ~ u1 + x, u1 ~ x) |>
#   nodecolor(~y1+y2+y3, value="orange") |>
#   nodecolor(~z1+z2+z3, value="navajowhite1") |>
#   nodecolor(~u1+u2, value=c("lightblue", "lavender"), shape="ellipse") |>
#   nodecolor(~x, value="palegreen3") |>
#   labels(list(y1="$y_1$", y2="$y_2$", y3="$y_3$",
#               z1="$z_1$", z2="$z_2$", z3="$z_3$",
#               u1="$\\eta_1$", u2="$\\eta_2$", x="$x$"))
# 
# # Fixed positions of nodes
# rows <- c(y1=1, y2=1, y3=1, z1=1, z2=1, z3=1,
#           u1=2, u2=2, x=3)
# cols <- c(y1=1, y2=2, y3=3, z1=4, z2=5, z3=6,
#           u1=2, u2=5, x=3.5)
# 
# tikz_lvm(m, rows = rows, cols = cols,
#          text.size = "Large", xsep = 2,
#          file = "sem.svg")


## -----------------------------------------------------------------------------
#| echo: false
#| eval: !expr exists("has_latex") && has_latex
# fig("sem.svg")

