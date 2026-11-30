# Render the user guide to docs/index.html (GitHub Pages: main, /docs). Run from the package root after installing.
rmarkdown::render("inst/guide/JARA2_user_guide.Rmd", output_file = "index.html",
                  output_dir = "docs", envir = new.env())
