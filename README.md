# nicholasnray.com

The code underlying my website, [nicholasnray.com](https://nicholasnray.com).

The site is built with [R Markdown websites](https://bookdown.org/yihui/rmarkdown/rmarkdown-site.html) and hosted on GitHub Pages.

## Structure

- `index.Rmd`, `research.Rmd`, `teaching.Rmd`: page sources
- `_site.yml`: site name and navbar
- `style.css`, `header.html`: shared styling and `<head>` content
- `index_files/`, `research_files/`, `teaching_files/`: images, papers, and other downloads

## Building

From R in the project root (or open `Website.Rproj` in RStudio and click **Build Website**):

```r
rmarkdown::render_site()
```

The rendered `.html` files are written to the project root (`output_dir: "."`), so commit them along with the `.Rmd` changes for GitHub Pages to pick them up.
