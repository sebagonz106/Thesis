# Thesis
Phase transition analysis of the Number Partitioning Problem using heuristic, complete and stocastic algorithms

## Compilación (LaTeX)

La clase `document/uhthesis.cls` carga `biblatex` con `backend=biber`, por lo que la secuencia de compilación correcta es, desde `document/`:

```
pdflatex Thesis.tex
biber Thesis
pdflatex Thesis.tex
pdflatex Thesis.tex
```

Si se cambia de backend (por ejemplo, de `bibtex` a `biber` o viceversa), limpiar primero los archivos auxiliares antiguos: `.aux`, `.bbl`, `.bcf` y `.run.xml`.
