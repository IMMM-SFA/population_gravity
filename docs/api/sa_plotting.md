# Plotting

Figures from sensitivity analysis results. Each function takes a dictionary of results by state and returns a Matplotlib figure.

```python
from population_gravity.sa import load_state_results
from population_gravity.sa.plotting import plot_sobol_s1_st_bars

results = {"vermont": load_state_results("vermont", "notebooks/sa_outputs")}
plot_sobol_s1_st_bars(results, state="vermont").savefig("vermont.png")
```

::: population_gravity.sa.plotting
    options:
      show_root_heading: false
      show_docstring_description: false
