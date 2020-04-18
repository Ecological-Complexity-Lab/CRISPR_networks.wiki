Host-spacer networks in simulation 12499
================
Shai Pilosof
April 16, 2020

    ## [1] "mu1e-7_initialDiffDp1_S10P15_R-12499"

    ## Parsed with column specification:
    ## cols(
    ##   Recordtime = col_double(),
    ##   id = col_double(),
    ##   parent_id = col_double(),
    ##   creation_time = col_double()
    ## )

    ## Warning: `data_frame()` is deprecated as of tibble 1.1.0.
    ## Please use `tibble()` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_warnings()` to see where this warning was generated.

![](trees-1.png)<!-- -->

    ## Parsed with column specification:
    ## cols(
    ##   Recordtime = col_double(),
    ##   id = col_double(),
    ##   parent_id = col_double(),
    ##   creation_time = col_double()
    ## )

![](trees-2.png)<!-- -->

``` r
test_PD_modules<- function(tree, module_object, node_start_letter){
  # Phylogenetic signal analysis
  D <- ape::cophenetic.phylo(tree) # Phyloegentic distance
  D <- matrix_to_list_unipartite(D, directed = T) # Use directed to make sure that the from column has all the nodes (need it for joining later)
  D <- D$edge_list
  
  # Difference between tree and matrix
  nodes_in_modules <- module_object$modules %>%
    filter(str_starts(node_name, node_start_letter)) %>%
    distinct(node_name) %>%
    mutate(node_name=str_replace_all(node_name, pattern = '\\.', ''))
  nodes_in_modules <- nodes_in_modules$node_name
  nodes_in_tree <- tree$tip.label
  # print(setdiff(nodes_in_modules, nodes_in_tree)) # In modules but not in tree
  # print(setdiff(nodes_in_tree, nodes_in_modules)) # In tree but not in modules
  # Overlapping nodes:
  overlapping <- intersect(nodes_in_tree, nodes_in_modules)
  
  # Observed modules
  M_obs <- module_object$modules %>%
    filter(str_starts(node_name, node_start_letter)) %>%
    mutate(node_name=str_replace_all(node_name, pattern = '\\.', '')) %>%
    filter(node_name %in% overlapping) %>%
    rename(m=module_level1) %>%
    select(node_name, m)
  
  #Mean PDistance between hosts within modules
  D_obs <- M_obs %>%
    inner_join(D, by=c('node_name'='from')) %>% # join PD distances
    rename(d=weight) %>%
    arrange(m, node_name) %>%
    group_by(m) %>% # Per module
    filter(to %in% node_name) %>% #Host pairs within a module
    summarise(d_mean=mean(d), mod_size=n())
  D_obs_mean <- mean(D_obs$d_mean)
  
  # print('Observed network:')
  # print(D_obs)
  
  #Shuffle to create permuted modules of the same size,
  #and recalculate the meand PD within modules. The shuffling permutes the ID of the strains.
  D_perm <- NULL
  nperm <- 500
  for (i in 1:nperm){
    # print(i)
    D_perm %<>% bind_rows(
      M_obs %>%
        mutate(node_name=sample(node_name, replace = F)) %>%
        inner_join(D, by=c('node_name'='from')) %>% # join PD distances
        rename(d=weight) %>%
        arrange(m, node_name) %>%
        group_by(m) %>% # Per module
        filter(to %in% node_name) %>% #Host pairs within a module
        summarise(d_mean=mean(d)) %>% # Calculate mean PD within modules
        mutate(run=i)
    )
  }
  
  # Null hypothesis is that the permuted distance is smaller than the observed for
  # each module (i.e., no signal). If we reject this hypothesis then there is
  # phylogenetic signal because the observed PD beteween hosts within each module
  # would be smaller than expected by chance (closely related hosts share a module).
  
  # Plot the means
  plt_across_modules <- 
    D_perm %>% group_by(run) %>%
    summarise(D_perm_mean=mean(d_mean)) %>%
    ggplot(aes(x=D_perm_mean))+geom_histogram()+geom_vline(xintercept = D_obs_mean)
  
  result_across_moduels <-
    D_perm %>% group_by(run) %>%
    summarise(D_perm=mean(d_mean)) %>%
    mutate(test=D_perm<D_obs_mean) %>%
    summarise(pvalue=sum(test)/nperm) %>%
    mutate(res=ifelse(pvalue<0.05,'Signal','No signal'))
  
  # This can also be tested per module
  plt_within_modules <-
    D_perm %>%
    full_join(D_obs, by='m') %>%
    rename(d_perm=d_mean.x, d_obs=d_mean.y) %>%
    ggplot(aes(x=d_perm))+
    geom_histogram()+
    facet_wrap(~m)+
    geom_vline(data = D_obs, aes(xintercept = d_mean))
  
  result_within_moduels <-
    D_perm %>%
    full_join(D_obs, by='m') %>%
    rename(d_perm=d_mean.x, d_obs=d_mean.y) %>%
    mutate(test=d_perm<d_obs) %>%
    group_by(m) %>%
    summarise(pvalue=sum(test)/nperm) %>%
    mutate(Signif=ifelse(pvalue<0.05,'Signal','No signal'),
           Signif_Bonferroni=ifelse(pvalue<0.05/nrow(D_obs),'Signal','No signal')) # Need to divide by number of modules for Bonferroni correction
  
  out <- list(D_obs=D_obs,
              D_obs_mean=D_obs_mean,
              plt_across_modules=plt_across_modules,
              plt_within_modules=plt_within_modules,
              result_across_moduels=result_across_moduels,
              result_within_moduels=result_within_moduels,
              nodes_in_modules=nodes_in_modules,
              nodes_in_tree=nodes_in_tree,
              overlapping=overlapping)
  return(out)
}
```

# Host-spacer networks

In this simulation there are 3 VDRs.

    ## # A tibble: 3 x 4
    ##   start   end regime_type duration
    ##   <dbl> <dbl> <chr>          <dbl>
    ## 1     1    24 VDR               23
    ## 2   124   231 VDR              107
    ## 3  1661  1756 VDR               95

## Significance of host-spacer networks

We aggregate the networks within each VDR. The network for VDR 1 is not
significantly modular because it si very small. The other two are
significantly modular.

    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."
    ## [1] "VDR 1 Pvalue for modularity: 0.67"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."

    ## Warning in run_infomap_monolayer(x, infomap_executable = "Infomap", flow_model =
    ## "undirected", : pvalue is not really 0, it is <0.01

    ## [1] "VDR 2 Pvalue for modularity: 0"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."

    ## Warning in run_infomap_monolayer(x, infomap_executable = "Infomap", flow_model =
    ## "undirected", : pvalue is not really 0, it is <0.01

    ## [1] "VDR 3 Pvalue for modularity: 0"

## Phylogenetic distance in host-spacer networks

**This is done exactly as for the empirical network analysis of Russia
2010**

We shuffle the observed networks to create permuted modules of the same
size and recalculate the mean PD within modules. The shuffling permutes
the ID of the strains. The null hypothesis is that the permuted distance
is smaller than the observed for each module (i.e., no signal). If we
**reject** this hypothesis then there is phylogenetic signal because the
observed PD beteween hosts within each module would be smaller than
expected by chance (closely related hosts share a module). We see that
if we consider the mean of mean PD across modules then we indeed reject
this hypothesis, so there is a phylogenetic signal.

We see mixed results. In VDRs 1 and 2 there is no phylogenetic signal.
In the third, it depends how you test (across modules or within modules)
and in which modules.

    ## [1] "------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Observed network:"
    ## # A tibble: 4 x 3
    ##       m d_mean mod_size
    ##   <int>  <dbl>    <int>
    ## 1     1  2017.        6
    ## 2     2  2430.        6
    ## 3     3  1328.        6
    ## 4     5   305.        2

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-1.png)<!-- -->

    ## # A tibble: 1 x 2
    ##   pvalue res      
    ##    <dbl> <chr>    
    ## 1  0.234 No signal

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-2.png)<!-- -->

    ## # A tibble: 4 x 4
    ##       m pvalue Signif    Signif_Bonferroni
    ##   <int>  <dbl> <chr>     <chr>            
    ## 1     1  0.61  No signal No signal        
    ## 2     2  0.91  No signal No signal        
    ## 3     3  0.386 No signal No signal        
    ## 4     5  0.048 Signal    No signal        
    ## [1] "------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Observed network:"
    ## # A tibble: 17 x 3
    ##        m d_mean mod_size
    ##    <int>  <dbl>    <int>
    ##  1     1  2913.      462
    ##  2     2  2427.      156
    ##  3     3  1942.      132
    ##  4     4  1881.       56
    ##  5     5  2957.       90
    ##  6     6  2880.      110
    ##  7     7  4184.       72
    ##  8     8  2807.       90
    ##  9     9  2494.       90
    ## 10    10  3358.       72
    ## 11    11  2766.       72
    ## 12    12  3626.       42
    ## 13    13  4361.       30
    ## 14    14  2683.       30
    ## 15    15  1854.        6
    ## 16    16  2828.        2
    ## 17    17  1847.        2

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-3.png)<!-- -->

    ## # A tibble: 1 x 2
    ##   pvalue res      
    ##    <dbl> <chr>    
    ## 1  0.192 No signal

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-4.png)<!-- -->

    ## # A tibble: 17 x 4
    ##        m pvalue Signif    Signif_Bonferroni
    ##    <int>  <dbl> <chr>     <chr>            
    ##  1     1  0.548 No signal No signal        
    ##  2     2  0.08  No signal No signal        
    ##  3     3  0.004 Signal    No signal        
    ##  4     4  0.022 Signal    No signal        
    ##  5     5  0.568 No signal No signal        
    ##  6     6  0.5   No signal No signal        
    ##  7     7  1     No signal No signal        
    ##  8     8  0.374 No signal No signal        
    ##  9     9  0.198 No signal No signal        
    ## 10    10  0.862 No signal No signal        
    ## 11    11  0.358 No signal No signal        
    ## 12    12  0.94  No signal No signal        
    ## 13    13  1     No signal No signal        
    ## 14    14  0.356 No signal No signal        
    ## 15    15  0.076 No signal No signal        
    ## 16    16  0.43  No signal No signal        
    ## 17    17  0.17  No signal No signal        
    ## [1] "------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Observed network:"
    ## # A tibble: 16 x 3
    ##        m d_mean mod_size
    ##    <int>  <dbl>    <int>
    ##  1     1  4057.     1122
    ##  2     2  3542.     1190
    ##  3     3  3967.      992
    ##  4     4  2306.      306
    ##  5     5  3786.      420
    ##  6     6  3113.      462
    ##  7     7  3357.      210
    ##  8     8  3915.      240
    ##  9     9  4540.       30
    ## 10    10  4497.       20
    ## 11    11  3526.       30
    ## 12    12  4602.       12
    ## 13    13  5244.        6
    ## 14    14  3344.        2
    ## 15    15  4326.        2
    ## 16    16  3347.        2

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-5.png)<!-- -->

    ## # A tibble: 1 x 2
    ##   pvalue res   
    ##    <dbl> <chr> 
    ## 1  0.002 Signal

    ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.

![](host_spacer%20phylogenetic%20distance-6.png)<!-- -->

    ## # A tibble: 16 x 4
    ##        m pvalue Signif    Signif_Bonferroni
    ##    <int>  <dbl> <chr>     <chr>            
    ##  1     1  0.072 No signal No signal        
    ##  2     2  0     Signal    Signal           
    ##  3     3  0.016 Signal    No signal        
    ##  4     4  0     Signal    Signal           
    ##  5     5  0.006 Signal    No signal        
    ##  6     6  0     Signal    Signal           
    ##  7     7  0     Signal    Signal           
    ##  8     8  0.048 Signal    No signal        
    ##  9     9  0.684 No signal No signal        
    ## 10    10  0.682 No signal No signal        
    ## 11    11  0.024 Signal    No signal        
    ## 12    12  0.666 No signal No signal        
    ## 13    13  0.918 No signal No signal        
    ## 14    14  0.082 No signal No signal        
    ## 15    15  0.574 No signal No signal        
    ## 16    16  0.092 No signal No signal

# Infection networks

## Significance of modularity

We test for significance at the end of each VDR, after the infection
network has been built. The three infection networks are significantly
modular.

    ## [1] "----------------------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."

    ## Warning in run_infomap_monolayer(x, infomap_executable = "Infomap", flow_model =
    ## "undirected", : pvalue is not really 0, it is <0.01

    ## # A tibble: 1 x 2
    ##   pvalue res   
    ##    <dbl> <chr> 
    ## 1      0 Signal
    ## # A tibble: 0 x 4
    ## # … with 4 variables: m <int>, pvalue <dbl>, Signif <lgl>,
    ## #   Signif_Bonferroni <lgl>
    ## [1] "----------------------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."

    ## Warning in run_infomap_monolayer(x, infomap_executable = "Infomap", flow_model =
    ## "undirected", : pvalue is not really 0, it is <0.01

![](infection%20networks-1.png)<!-- -->

    ## # A tibble: 1 x 2
    ##   pvalue res      
    ##    <dbl> <chr>    
    ## 1  0.586 No signal
    ## # A tibble: 13 x 4
    ##        m pvalue Signif    Signif_Bonferroni
    ##    <int>  <dbl> <chr>     <chr>            
    ##  1     1  0.604 No signal No signal        
    ##  2     2  0.954 No signal No signal        
    ##  3     3  0.11  No signal No signal        
    ##  4     4  0.006 Signal    No signal        
    ##  5     5  0.416 No signal No signal        
    ##  6     6  0.68  No signal No signal        
    ##  7     7  0.216 No signal No signal        
    ##  8     8  0.996 No signal No signal        
    ##  9     9  0.238 No signal No signal        
    ## 10    11  0.798 No signal No signal        
    ## 11    12  0.452 No signal No signal        
    ## 12    13  0.224 No signal No signal        
    ## 13    14  0.144 No signal No signal        
    ## [1] "----------------------------------------"
    ## [1] "Input: a bipartite edge list"
    ## [1] "Shuffling..."

    ## Warning in run_infomap_monolayer(x, infomap_executable = "Infomap", flow_model =
    ## "undirected", : pvalue is not really 0, it is <0.01

![](infection%20networks-2.png)<!-- -->![](infection%20networks-3.png)<!-- -->

    ## # A tibble: 1 x 2
    ##   pvalue res      
    ##    <dbl> <chr>    
    ## 1  0.168 No signal
    ## # A tibble: 10 x 4
    ##        m pvalue Signif    Signif_Bonferroni
    ##    <int>  <dbl> <chr>     <chr>            
    ##  1     1  0.376 No signal No signal        
    ##  2     2  0.642 No signal No signal        
    ##  3     3  0.604 No signal No signal        
    ##  4     4  0.122 No signal No signal        
    ##  5     5  0     Signal    Signal           
    ##  6     6  0.358 No signal No signal        
    ##  7     7  0.592 No signal No signal        
    ##  8     8  0.042 Signal    No signal        
    ##  9     9  0.72  No signal No signal        
    ## 10    10  0.774 No signal No signal

    ## # A tibble: 3 x 6
    ##      hr pvalue n_hosts n_spacer n_interactions n_modules
    ##   <dbl>  <dbl>   <int>    <int>          <int>     <dbl>
    ## 1    24      0       3        2              3         2
    ## 2   231      0      37       45            163        14
    ## 3  1756      0      20       57            167        10
