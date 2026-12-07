- Received Shaokang code from Prof. Mai on 17 NOV, 2026.

- Folder "17 NOV, 2026" Shaokang code is used to replicate the results from the paper 
  titled **The robust nearest shrunken centroids classifier for high-dimensional heavy-tailed data**

- On 17NOV2026 found FarmTest was removed from CRAN, used AI to install the library "FarmTest" using the code below

      install.packages(c("Rcpp", "RcppArmadillo"))
      url <- "https://cran.r-project.org/src/contrib/Archive/FarmTest/FarmTest_2.2.0.tar.gz"
      tf  <- tempfile(fileext = ".tar.gz")
      download.file(url, tf, mode = "wb")
      td  <- tempfile(); untar(tf, exdir = td)
      pkg <- file.path(td, "FarmTest")
      # remove the old C++11 requirement from the build files
      for (f in list.files(file.path(pkg, "src"), pattern = "^Makevars", full.names = TRUE)) {
        x <- readLines(f); writeLines(x[!grepl("CXX_STD", x)], f)
      }
      d <- file.path(pkg, "DESCRIPTION")
      x <- readLines(d); writeLines(x[!grepl("^SystemRequirements", x)], d)
      install.packages(pkg, repos = NULL, type = "source")
      library(FarmTest)
      
- Inside the folder "17 NOV, 2026", the code is used to replicate the original results after the code is consolidated.
- inside the folder "22 NOV, 2026", contamination added on the generated data.
- Inside "1 DEC, 2026", TF-RNSC and RNSC are compared with NSC(Transformed) for Models N1, N4, N5 as in 
  the paper coordinate-wise corruption