Before we start, we need a working directory.

Make a directory (folder) in a place where you can output files. For example, in your Documents folder.

Next, we recommend you download the entire GitHub repository to your working directory so that you have all the code examples and data.

Go [here](https://github.com/ggloor/CoDa_microbiome_tutorial) And download the zip file. Decompress the file in your working directory.

![](https://github.com/ggloor/CoDa_microbiome_tutorial/blob/master/download.jpg)



Now open R (or RStudio) and set your working directory by typing the commands in your Console:
````r
setwd("...")
````

in which, the "..." is the specific pathway, e.g.,

in Windows: 
````r
setwd("C:/Users/User Name/Documents/FOLDER")
````

in Macs:
````r
setwd("/Users/User Name/Documents/FOLDER")
````

#### Load packages
We need to load the packages we'll be using. You will have had to previously installed the packages.
````r
library("compositions")
````
And then
````r
library("zCompositions")
````


The Dataset
------
The example data we are using is from the Human Microbiome Project (HMP) and are 16S rRNA gene sequenced samples from Attached keratinized gingiva (gums) (ak) and Outside the gum plaque (op)

#### Using your own data

You are welcome to bring your own data to work though.

Data files are expected to be in a very simple format. Please ensure that they are in the following format if you are using your own data. 

### _It is absolutely essential that if you bring your own raw data that you bring tables of raw OTU counts and NOT tables of proportions or normalized abundances!_

The OTU table should be a tab-delimited file with the OTU names as row-names and the sample identifiers as column names. Make a special effort to have row and sample names simple with no spaces, or any characters that are not letters, numbers or the underscore character. It is simplest if your row and column names start with a letter, but this is not mandatory.

The taxon table should be a tab-delimited file with row names matching (exactly!) the row names in the OTU table. A different order is fine, but they should match exactly! Column names should be taxonomic levels and be all lower case. 

Example OTU and taxon tables are given below (note that spaces are used instead of tabs in this example).

````r
# sample OTU table format
OTU_IDs    A1    A20    A3    B6    B10 ...
o1         10    100     3    59      9 ...
o2          0      2     5    46      8 ...
...

# sample taxon table format
OTU_IDs    phylum            family               genus 
o1         Proteobacteria    Neisseriaceae        Simonsiella
o2         Fusobacteria      Fusobacteriaceae     Leptotrichia
...

````