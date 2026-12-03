# Union-Find for Molecular Cluster Detection 
###  CHEM 274B Micropresentation <BR> 
Shivali Kanwar, Sia Puri, Monica Wang, and Danielle Borgonia

## Project and Repository Overview
Our project focuses on the Union-Find (also known as Disjoint Set Union) data structure and its uses for molecular cluster detection. This data structure provides a mechanism to manage two (or more) disjoint sub-sets. In this demo, we implement the `find(x)`, `union(x, y)`, and `get_components` methods. 

This repository outlines the code used for our micro-presentation on union-find for molecular cluster detection. 

This GitHub repository contains the `Union_Find_Demo.ipynb `file, which holds the primary code used for this project. Additionally, the `Requirements.txt` file contains the necessary packages to run the file, which can all be installed with a single command: 'pip install -r Requirements.txt.'

This code uses the libraries `pandas`, `numpy`, and `networkx`. 

## The Data
To aid in demonstrating our code, we utilized published data from Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects (refer to the Notes section below). Specifically, we used the `CRISPRGeneEffect` from their publication repository that was built from genome-wide CRISPR knockout screens (Dempster et al., 2021). 

The overall data set looks into the question: **if you knock out gene X in cancer cell line Y with CRISPR, how much does the cancer cell's growth or survival drop?**

The rows are different cancer cell lines with unique `ModelIDs`. The columns are different genes with `SYMBOL (EntrezID)`. The cell value represents Chronos gene effect score where:
1. NaN means the gene wasn't screened or was filtered
2. 0 means the gene knockout had no effect on growth
3. Negative value means the knockout reduces fitness, so the cancer cell depends on that gene
4. Positive value potentially means the knockout gives a mild growth advantage 

## The Code
For our implementation, we designed a `Unionfind` class with three methods: `find(x)`, `union(x, y)`, and `get_components`. 
### `find(x)`
```python
def find(self, x):
    # find root using path compression
    if self.parent[x] != x:
        self.parent[x] = self.find(self.parent[x])
    return self.parent[x]
```
Our `find(x)` method (seen above) finds the root / "representative" of the tree containing the object of interest. It does so by recursively finding the parent node until the root is found. <BR>
Additionally, this method implements **path compression** by replacing each traversed node's parent to point directly towards the root node. This allows for future find calls to be quicker and more efficient.

### `union(x, y)`
```python
def union(self, x, y):
    # find roots of both elements
    root_x = self.find(x)
    root_y = self.find(y)

    # alr in same component
    if root_x == root_y:
        return

    # attach smaller tree to larger tree
    if self.size[root_x] < self.size[root_y]:
        root_x, root_y = root_y, root_x

    self.parent[root_y] = root_x
    self.size[root_x] += self.size[root_y]
```
Our `union(x, y)` method (seen above) provides the ability to combine two subsets. It first uses the aforementioned `find(x)` method to find the root of both subsets. With **Union by Size** and each subset's size, the smaller subset's root (and the rest of the subset) becomes a child node of the larger subset's root.  

### `get_components`
```python
    def get_components(self):
        # group elements by their representative root
        components = {}
        for x in self.parent:
            root = self.find(x)

            if root not in components:
                components[root] = []

            components[root].append(x)
        return list(components.values())
```
Our additional `get_components` method returns a list of all elements by their representative root 

### Notes

While the full data set was used for the `Union_Find_Demo.ipynb`, only the first 1000 rows were uploaded to the github repo. Due to the size of our data file `"CRISPRGeneEffect.csv"` being larger than the accepted size for GitHub (rejects any file over 100 MB), we were unable to upload the full data file. Instead, we provided a subset of the csv file. Here is the [link](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2026Q3&filename=CRISPRGeneEffect.csv) to where we found and downloaded the `"CRISPRGeneEffect.csv"` file. 

## References

1. Dempster, J. M., Boyle, I., Vazquez, F., Root, D. E., Boehm, J. S., Hahn, W. C., Tsherniak, A., & McFarland, J. M. (2021). Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biology*, 22, 343. https://doi.org/10.1186/s13059-021-02540-7

2. DepMap, Broad (2026). DepMap 26Q3 Public. Figshare+. Dataset. https://depmap.org/portal/

3. DepMap: The Cancer Dependency Map Project at Broad Institute. https://depmap.org/portal/