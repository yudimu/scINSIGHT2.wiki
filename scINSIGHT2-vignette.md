
Integration of heterogeneous single-cell gene expression data including individual-level information using scINSIGHT2

This vignette demonstrates how to use scINSIGHT2 package to analyze multiple single-cell gene expression matrices and how to obtain the factorized results from its returned objects. All datasets and obtained objects are included.

## Load data
scINSIGHT2 requires a Seurat object as input, which includes the count matrix for all samples, the corresponding sample index, and individual-level covariates (e.g., age, gender, BMI). Users only need to provide the original raw count matrix, and the calculation of the log library size factor and highly variable genes will be performed automatically (another option is to provide the log library size factor). Here, we demonstrate using our simulation data as an example.


```{r load data, echo=TRUE, message=FALSE, warning=FALSE, results='hide'}
library(scINSIGHT2)
```

### Main components of the input Seurat object

Sample index should be included as `orig.ident` in `meta.data`. In this simulation data set, we have 10 samples, and each sample has 500 cells and 2000 common genes.   


```{r main components, echo=TRUE, message=TRUE}
table(sim_object@meta.data$orig.ident)
```

```
##   1   2   3   4   5   6   7   8   9  10
## 500 500 500 500 500 500 500 500 500 500
```

Additionally, the `meta.data` includes `age`, `BMI`, `gender`, `condition1`, `condition2`. We assume there are three conditions: healthy, mild, and severe. To represent these conditions, we use two dummy variables, `condition1` and `condition2`. For gender, a value of 1 represents male and 0 represents female. Here, in the simulation, age and BMI are scaled. In general analysis, users can choose to either scale the continuous variables or not.

```{r covariates, echo=TRUE, message=TRUE}
#gender
table(sim_object@meta.data$gender)
#mild, condition1
table(sim_object@meta.data$condition1)
#severe, condition2
table(sim_object@meta.data$condition2)
```

```
##    0    1
## 3000 2000
##    0    1
## 4500  500
##    0    1
## 2000 3000
```

## Run scINSIGHT2 algorithm
 
After we have prepared the Seurat object, we can use `scINSIGHT2_estimate` to run the scINSIGHT2 algorithm. The most important parameters in this function are:

* *p_candidate*. Candidate number(s) of metagene(s), an integer or vector specifying the candidate number(s) of latent variable(s). Users can input either a integer or a vector of candidates. If input a vector, the function will select the optimal value. There is no specific rule to set the candidates, we suggest if you have a small dataset, you can try $p\leq 10$; for relatively large dataset, you can set $p$ in the range of 10 to 30.

* *B*. Integer value specifying the number of candidate seeds for each candidate latent dimension `p` (defaults to 1). For example, if `B` is 5, then the candidate seeds are `c(1,2,3,4,5)`.

* *libsize*. A vector of library size for each cell or NULL (defaults to NULL). If the users provide the complete count matrix, they can ignore this parameter, since the library size will be automatically calculated and the top 2000 highly variable genes will be selected. However, if the highly variable genes were already been selected by original study, then users should provide the corresponding library sizes.

* *num.cores*. An integer specifying the number of cores used for parallel computation (defaults to 1). We recommend setting this parameter to match the value of `B` to allow for simultaneous estimation with different seeds.

* *out.dir*. The output directory, which saves all the intermediate results under different latent dimensions and seeds. 

This code chunk shows how to run the main function of scINSIGHT2. To save time, users of this tutorial don't need to run the code, since the estimation results are embedded in the tutorial.

```{r run scINSIGHT2, eval=FALSE, echo = TRUE, message=TRUE, results='hide'}
#Run scINSIGHT2 main function
final_result = scINSIGHT2_estimate(sim_object, p_candidate = c(3,4,5,6,7,8,9,10), 
                                   B = 10, num.cores = 10, maxIter = 5000, libsize = libsize, 
                                   out.dir = './test_results/')
```

## Intepret scINSIGHT2 results
After we run the `scINSIGHT2_estimate` function on this simulation data, the final results will be saved as a list. In this example, the selected number of metagenes `p` is 4, with the corresponding `seed` as 6. Each column within the latent matrix `U_norm` signifies a distinct normalized metagene. The `V` matrix, on the other hand, represents the associated loadings of the metagenes. The variable `time` records the total time of the computation. To access the specific runtime information corresponding to a particular `p` and `seed` combination, please refer to the specific `.rds` file located under the output directory. `clusters` saves the clustering results based on normalized metagenes using Louvain method. 

```{r results, echo=TRUE}
#Latent factor (normalized)
print(head(final_result[['U_norm']]))

#Factor loading
print(head(final_result[['V']]))

#Total running time
print(final_result[['time']])
```

```
##            [,1]       [,2]        [,3]      [,4]
## [1,] 0.11016458 -0.8190730 -0.22259674 -1.907047
## [2,] 0.75158039 -0.8338523  0.40397122 -1.683789
## [3,] 0.72940992 -1.0037241  0.41158910 -1.678177
## [4,] 0.73192751 -0.8159401  0.40874273 -1.726297
## [5,] 0.09606031 -0.7478355 -0.20489006 -1.937571
## [6,] 0.22065916 -0.8910861  0.02265082 -1.976662

##             [,1]       [,2]       [,3]        [,4]
## [1,]  0.80110543  0.0000000  0.0000000  0.00000000
## [2,]  0.41715242  0.1013504  0.0000000  0.00000000
## [3,]  0.15575446  0.2961463  0.1328865  0.00000000
## [4,]  0.72814593 -0.1205861 -0.0153658  0.34399213
## [5,]  0.17425296  0.2876467  0.1184611 -0.02334409
## [6,] -0.00830176  0.2900605 -0.2229521 -0.13562305

## Time difference of 21.75669 hours
```

We additionally provide the following parameters in the list: `beta`, which represents coefficients in the generalized linear model; `iter`, indicating the number of iterations required to meet the stopping rule under the specified configuration with the selected number of metagenes and seed; and `sigma`, denoting the estimated standard deviation in `U`.  


Since we have known cell type annotation in our simulation study, we are able to calculate adjusted Rand index (ARI) to evaluate the clustering result. Here we use the `ARI` function from `aricode` package.  


```{r clustering ARI}
#Clustering results
clusters = final_result[['clusters']]
clusters = unlist(clusters)

#Calculate ARI
library(aricode)
ARI(clusters, cell_type)
```

```
## [1] 0.917813
```

Additionally, the covariate-specific integration index is calculated for each covariate using build in function `integration_score`. This index is between 0 and 1, and a larger value indicates that the cells of a specific covariate are well mixed.       

`integration_score` function has following parameters:  

* *matrix*. The normalized latent variables. This is the `U_norm` matrix in the list of `final_result`.  

* *covariates*. A list of covariate vectors.  


The other two parameters are recomended to set as defaults:  

* *s*. The number of cells that are closest neighbors of cell $i$ (defaults to 50).  

* *l*. The number of cells that are in a larger neighborhood of cell $i$ (defaults to 500).

```{r integration index}
#Calculate integration index
integrated = final_result[['U_norm']]
covariates = list(sim_object@meta.data$age, sim_object@meta.data$BMI,  
                  sim_object@meta.data$gender, sim_object@meta.data$condition, 
                  sim_object@meta.data$individual)

integration_score = integration_score(final_result[['U_norm']], covariates=covariates)
names(integration_score) = c('age', 'gender', 'BMI', 'condition', 'individual')

#print integration_score for BMI
integration_score$BMI
```

```
## [1] 0.9550536
```

## tSNE plots colored by covariates

In this section, we show how to draw tSNE plots colored by cluster, sample, age, BMI, gender, condition and cell type. We present tSNE plots colored by cell type and BMI as examples.

```{r tSNE}
set.seed(1)
tsne_input = final_result$U_norm

#tSNE plots
library(Rtsne)
tsne.U_test <- Rtsne(tsne_input, check_duplicates = F)

tsne_plot = data.frame(x = tsne.U_test$Y[,1], y = tsne.U_test$Y[,2],
                       celltype = as.factor(cell_type),
                       age = sim_object@meta.data$age,
                       BMI = sim_object@meta.data$BMI,
                       gender = as.factor(sim_object@meta.data$gender),
                       condition = as.factor(condition),
                       individual = as.factor(sim_object@meta.data$orig.ident),
                       clusters = as.factor(clusters))


#Set colors from RColorBrewer package
library(RColorBrewer)
library(ggplot2)

#Use color palette to get more colors
getPalette_Set1 = colorRampPalette(brewer.pal(9, "Set1"))
getPalette_Dark = colorRampPalette(brewer.pal(8, "Dark2"))

#Cell type
colourCount = length(unique(tsne_plot$celltype))
p1 = ggplot(tsne_plot) +
  geom_point(aes(x=x, y=y, color=celltype), size = 0.5) + 
  scale_color_manual(values = getPalette_Set1(colourCount)) + 
  theme(
    axis.text = element_text(size = 10, face = 'bold'),
    axis.title = element_text(size = 10, face = 'bold'),
    legend.title = element_text(size = 12, face = 'bold'),
    legend.text = element_text(size = 10, face = 'bold'),
    panel.grid = element_blank(),  # Remove grid
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = 'black'),  # Add axis lines
    axis.ticks = element_line(color = 'black'),   # Add axis ticks
    legend.key = element_blank(),
    legend.position = "bottom"
  ) +
  labs(
    title = 'Cell Type tSNE Plot',
    x = 'tSNE1',
    y = 'tSNE2',
    color = 'Cell type'
  ) +
  # Increase legend point size
  guides(color = guide_legend(override.aes = list(size = 3)))


p2 = ggplot(tsne_plot) + 
  geom_point(aes(x=x, y=y, color=BMI), size = 0.5) + 
  scale_color_continuous(low = 'lightgray', high = 'blue') + 
  theme(
    axis.text = element_text(size = 10, face = 'bold'),
    axis.title = element_text(size = 10, face = 'bold'),
    legend.title = element_text(size = 12, face = 'bold'),
    panel.grid = element_blank(),  # Remove grid
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = 'black'),  # Add axis lines
    axis.ticks = element_line(color = 'black'),  # Add axis ticks
    legend.position = "bottom"
  ) +
  labs(
    title = 'BMI tSNE Plot',
    x = 'tSNE1',
    y = 'tSNE2',
    color = 'BMI'
  )

library(cowplot)
plot_grid(p1, p2, nrow = 1, ncol=2)
```
<img width="976" alt="plots" src="https://github.com/user-attachments/assets/d1a435a7-00af-4522-bb77-b4811f2cc9d9">



