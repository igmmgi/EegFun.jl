# EDA: Eccrine Sweat Gland Biophysics & SCR Measures Demo

Interactive electrodermal activity (EDA) simulator illustrating eccrine sweat gland innervation, Edelberg's (1993) poral valve model, parallel skin conductance ($G_{\text{total}} = \sum G_i = 1 / R_{\text{total}}$), and standard event-related Skin Conductance Response (ER-SCR) measures.

## What It Shows

- **Edelberg's poral valve model**: sympathetic cholinergic bursts fill eccrine sweat ducts, raising intraductal pressure until pores open and skin conductance rises.
- **Conductance ($\mu\text{S}$) vs. resistance ($\text{k}\Omega$)**: parallel sweat glands sum linearly in conductance ($G = 1/R$), whereas identical drops in resistance correspond to very different sympathetic responses depending on baseline SCL.
- **Standard ER-SCR morphology (Dawson et al., 2007)**: live measurement markers for **Latency** ($1\text{–}3\text{ s}$), **Rise Time** ($1\text{–}3\text{ s}$), **SCR Amplitude** ($\mu\text{S}$), and **50% Half-Recovery Time ($\text{Rec } t/2$)** ($2\text{–}10\text{ s}$).

## Code

```julia
using EegFun
using GLMakie

EegFun.signal_example_eda_scr()
```

