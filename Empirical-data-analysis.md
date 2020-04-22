Empirical data analysis
================
Shai Pilosof
April 16, 2020

``` r
db <- dbConnect(SQLite(), dbname = '/Users/Shai/GitHub/ecomplab/CRISPR_networks/data/CRISPR_database_V2.sqlite')
```

# Analysis

We analyze the modular structure of host-spacer networks and the
weighted-nested structure of immunity networks in three data sets:
Yellowstone, Pseudomonas with virus cluster 3 and Russia 2010. In the
figures below the rows correspond to these 3 data sets, respectively.

## Host-spacr networks

In host spacer networks we test for significance by shuffling the
host-spacer network with an equiprobable algorithm. All the networks are
significantly modular.

``` r
plot_grid(Yellowstone$p1, Yellowstone$p2,
          Pseudomonas$p1, Pseudomonas$p2,
          Russia2010$p1, Russia2010$p2,
          ncol=2, nrow=3, align = 'vh', labels = letters[1:6], label_size = 16, scale = 0.95)
```

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](plots%20host-spacer-1.png)<!-- -->

## Host-spacr networks

In immunity networks we test for significance by shuffling the values of
interactions (model `r00_samp`). These are all significantly modular.

``` r
plot_grid(Yellowstone$p4, NULL,
          Pseudomonas$p4, Pseudomonas$p3,
          Russia2010$p4, Russia2010$p3,
          ncol=2, nrow=3, align = 'vh', labels = c('a','',letters[2:5]), label_size = 16, scale = 0.95)
```

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](plots%20immunity-1.png)<!-- -->

# Phylogenetic analysis

We look for phylogenetic signal in the host-spacer network of the Russia
2010 data set. The tree:

``` r
plot(tree)
```

![](plot%20tree-1.png)<!-- -->

But not all the strains appear in the tree and in the
    network.

``` r
phylo_dist_signif$nodes_in_modules # nodes_in_modules
```

    ##  [1] "M0624"  "M0608"  "M0534"  "M0515"  "M05043" "M05030" "M05025" "M0501" 
    ##  [9] "M0414"  "M04037" "M04029" "M04013" "M04010" "M0325"  "M0315"  "M03050"
    ## [17] "M03042" "M03027" "M03016" "M02311" "M02219" "M0216"  "M02113" "M02037"
    ## [25] "M02020" "M0132"  "M0121"  "M0113"  "M0102"

``` r
phylo_dist_signif$nodes_in_tree # nodes_in_tree
```

    ##  [1] "M05025" "M02311" "U328"   "M04010" "M04037" "M0515"  "M04013" "M03027"
    ##  [9] "M0325"  "M04029" "M0501"  "M0216"  "M0132"  "M02113" "M0624"  "M05043"
    ## [17] "M02037" "M03042"

``` r
phylo_dist_signif$overlapping # Overlapping
```

    ##  [1] "M05025" "M02311" "M04010" "M04037" "M0515"  "M04013" "M03027" "M0325" 
    ##  [9] "M04029" "M0501"  "M0216"  "M0132"  "M02113" "M0624"  "M05043" "M02037"
    ## [17] "M03042"

There are only 17 overlapping strains out of 29 in the network.

## Phylogenetic distance

First we calculate the mean phylogenetic distance between hosts within
modules, and the mean of these distances. Note that not all modules are
represented. This is because some of the modules have a single strain
(distance requires minimum 2), and because not all the strains in the
original network are included due to low overlap with strains in the
tree.

Now shuffle to create permuted modules of the same size and recalculate
the mean PD within modules. The shuffling permutes the ID of the
strains. The null hypothesis is that the permuted distance is smaller
than the observed for each module (i.e., no signal). If we **reject**
this hypothesis then there is phylogenetic signal because the observed
PD beteween hosts within each module would be smaller than expected by
chance (closely related hosts share a module). We see that if we
consider the mean of mean PD across modules then we indeed reject this
hypothesis, so there is a phylogenetic signal.

### Across modules using mean of PD means

``` r
phylo_dist_signif$result_across_moduels
```

    ## # A tibble: 1 x 2
    ##   pvalue res   
    ##    <dbl> <chr> 
    ## 1      0 Signal

``` r
phylo_dist_signif$plt_across_modules
```

![](across_modules-1.png)<!-- -->

### Within modules using mean PD

But we can also test this per module. Here we obtain a distribution per
module and estimate significane per module with or without Bonferroni
correction (reducing the threshold for significance by dividing 0.05 by
5
modules).

``` r
left_join(phylo_dist_signif$result_within_moduels, phylo_dist_signif$D_obs) %>% 
  select(m, mod_size, Signif_Bonferroni)
```

    ## # A tibble: 5 x 3
    ##       m mod_size Signif_Bonferroni
    ##   <int>    <int> <chr>            
    ## 1     1        2 No signal        
    ## 2     4        2 No signal        
    ## 3     5       12 No signal        
    ## 4     6        2 Signal           
    ## 5    11        2 No signal

``` r
phylo_dist_signif$plt_within_modules
```

![](within_modules-1.png)<!-- -->

``` r
dbDisconnect(db)
```
