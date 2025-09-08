### Downstream analysis of fivepseq output

## **Overview**

This Python script is designed to automate the process of collecting, analyzing, and visualizing output for [fivepseq software](https://github.com/lilit-nersisyan/fivepseq).


## **Features**

* **Data Aggregation:** Automatically finds and combines data from multiple **meta_counts_TERM.txt** files.  
* **TSI Calculation:**  
  * Calculates the mean of the first 100 positions for each sample to establish a baseline.  
  * Computes a Terminational Stalling Index (TSI) by normalizing the values at positions -17 and -16 against this baseline.  
  * Aggregates replicate data into single per-sample columns.  
* **Statistical Analysis & Visualization:**  
  * For each gene dataset, it generates a box plot.  
  * Each plot displays the overall one-way ANOVA p-value for the group, as well as p-values for all individual pairwise t-test comparisons.  
  * It generates additional plots comparing each group against a the "coding" gene dataset.  
* **Data Export:**  
  * Saves all intermediate and final data tables as tab-separated value (.tsv) files.  
  * For each plot generated, it saves a corresponding .tsv file containing all the raw statistical results (overall ANOVA and pairwise p-values).

## **Requirements**

The script requires Python 3 and the following libraries:

* pandas  
* matplotlib  
* seaborn  
* scipy

You can install them using pip:

pip install pandas matplotlib seaborn scipy

## **Usage**

1. **Place the Script:** Put the **5Pseq_analysis_counts_TERM.py** script in the directory that contains your sample folders.  
2. **Run the Script:**  
   python 5Pseq_analysis_counts_TERM.py

3. **Check the Output:** The script will print its progress to the terminal and generate the output files in the same directory.

## **Input Data Structure**

The script is designed to work with a specific directory structure. It searches for files matching this pattern from the directory it is run in:

*/fivepseq_out/fivepseq_counts/*_rep*.markdup.sorted/*/meta_counts_TERM.txt

* The top-level folder (*) can have any name.  
* The replicate folder (*_rep*.markdup.sorted) contains the replicate number.  
* The subfolder (*) represents the gene dataset.

## **Output Files**

The script will generate the following files in the directory where it is run:

### **Data Files**

* **combined_meta_counts_TERM.tsv**: The main combined data file, containing the position column and the raw second column from every input file found.  
* **combined_meta_counts_TERM_mean100.tsv**: The calculated mean of the first 100 values for each sample.  
* **combined_TerminationalStallingIndex.tsv**: The calculated TSI values for each replicate at positions -17 and -16.  
* **combined_TerminationalStallingIndex_perSample.tsv**: The TSI values with replicates combined into single sample columns. This is the data used for plotting.

### **Plot and Statistics Files**

For each gene dataset ("cluster"), the following files are generated:

* **combined_meta_counts_TERM_{cluster}_OneWayANOVA.png**: A box plot of the samples in the gene dataset, showing the overall ANOVA p-value and all pairwise t-test p-values.  
* **combined_meta_counts_TERM_{cluster}_statistics.tsv**: A text file containing the raw p-values displayed on the corresponding plot.

Additionally, for each gene dataset compared against the "coding" gene dataset:

* **combined_meta_counts_TERM_{cluster}_vs_coding_OneWayANOVA.png**: A box plot comparing the samples in the gene dataset against the samples in the "coding" gene dataset, with full statistical annotations.  
* **combined_meta_counts_TERM_{cluster}_vs_coding_statistics.tsv**: The corresponding statistics file for the "vs_coding" plot.