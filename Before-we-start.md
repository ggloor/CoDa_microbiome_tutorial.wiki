### Reading

You should read the pdf documents that are in the code directory of this repository. The README.txt file contains the list in the recommended order. Several papers are cited in these documents, and these will be a useful adjunct to the discussions in the course.

### Computing Requirements

You will need a working version of R and some packages for CoDaseq analysis

You can install base R as a direct download or via MacPorts (on OSX). You may also want to install RStudio as an interface to work in 

1. Install R
2. Install R Studio (optional)
3. Install packages

##### 1. Install R
For Windows :
- Download the binary setup file for R from the following link: [R for Windows](https://cran.r-project.org/bin/windows/base/)
- Open the downloaded .exe file and Install R


For Mac :
- Download the appropriate version of .pkg file form the following link: [R for Mac](https://cran.r-project.org/bin/macosx/)
- Open the downloaded .pkg file and Install R

##### 2. Install R Studio (optional)
- RStudio gives an interface to use R. If you are new to R you may want to use this. [Download RStudio](https://www.rstudio.com/products/rstudio/download/)

##### 3. Install packages
- We will need several specific packages to do CoDa analysis
- You will type (or copy and paste) this in your console

`install.packages(compositions)`  
`install.packages(zCompositions)`  
`install.packages(igraph)`  

- We will also need ALDEx2 via Bioconductor. Follow the installation [here](https://bioconductor.org/packages/release/bioc/html/ALDEx2.html)

- We will also need the code required to calculate phi. This is experimental at the moment and has been put into the 'chunk' directory in the course repository. It would be convenient to download this repository and to work inside it so that links to experimental code will work. When performing a phi calculation you will need to ensure that the chunk directory is available 

`source("chunk/R/propr-functions.R")`

***
If you prefer to use command line R and haven't installed RStudio, you will want a text editor to work in.

Some recommended ones:

Window, Mac, Linux:
* [Atom](https://atom.io) - _Very modern_
* [Sublime Text](http://www.sublimetext.com) - _Much like Atom, but eventually has popups to upgrade_

Mac:
* [TextWrangler](http://www.barebones.com/products/textwrangler/) - _This is my favourite_

Windows:
* [NotePad++](https://notepad-plus-plus.org) - _Functional, but ugly. See note below_

_Tips for Notepad++:_
* To view characters: view -> show symbol -> show end of line
* Change from windows to unix encoding: settings -> preferences -> new document -> format