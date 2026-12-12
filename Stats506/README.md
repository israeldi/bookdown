# 506_Project (Group 21)
This is the public repo for group project in STATS 506 at Umich

The topic is: Monte Carlo Simulation of Stock Portfolio in R, Matlab, and Python

## Read the tutorial and open the original files

The [published Group 21 tutorial](https://israeldi.github.io/bookdown/_book/monte-carlo-simulation-of-stock-portfolio-in-r-matlab-and-python.html) explains how the three implementations simulate correlated daily returns. Open the original [R script](https://github.com/israeldi/bookdown/blob/065c37a056305aeb69319d2afe56c04cd96f94e8/Stats506/FinalProject_R.R), [MATLAB script](https://github.com/israeldi/bookdown/blob/065c37a056305aeb69319d2afe56c04cd96f94e8/Stats506/FinalProject_Matlab.m), or [Python script](https://github.com/israeldi/bookdown/blob/065c37a056305aeb69319d2afe56c04cd96f94e8/Stats506/FinalProject_py.py). Each uses the same [historical adjusted closing prices (CSV)](https://github.com/israeldi/bookdown/blob/065c37a056305aeb69319d2afe56c04cd96f94e8/Stats506/Group21_ProjectData.csv).

## Run the original Python example

With Python 3, NumPy, pandas, and Matplotlib available, run the following from a local clone:

```sh
cd Stats506
python3 -i FinalProject_py.py
```

After closing the plot, enter the following at the Python prompt to view the day-30 mean, standard deviation, median, and two empirical percentiles:

```python
print(Avg_portf_returns, SD_portf_returns, Median_portf_returns, Avg_CI)
```

The original seed produced 1,000 simulated 30-day paths from 252 historical price observations. The day-30 mean was 0.46%, the standard deviation was 8.34%, and the median was 0.02%. The 2.5th and 97.5th percentiles were −15.44% and 18.60%.
