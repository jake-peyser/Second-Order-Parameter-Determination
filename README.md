# Second-Order Parameter Determination

This repository investigates improved methodologies for determining the characteristic damping ratio ($\zeta$) and natural frequency ($\omega_n$) of a forced second-order system. 

Building upon previous work (see [`Base-Excitation---Damping-Ratio-Determination`](https://github.com/jake-peyser/Base-Excitation---Damping-Ratio-Determination)), this procedure analyzes the Frequency Response Function (FRF) of the system to estimate its modal properties. See the attached documentation for further mathematical details.

---

## Example System

Consider the forced second-order system governed by:

$$\ddot{x} + 2\zeta\omega_n\dot{x} + \omega_n^2 x = f(t)$$

### System Parameters & Initial Conditions
* **Damping Ratio ($\zeta$):** $0.15$
* **Natural Frequency ($\omega_n$):** $0.75\text{ rad/s}$
* **Initial Conditions:** $x(0) = 0$, $\dot{x}(0) = 0$
* **Forcing Function:** $f(t) = e^{-0.1t}\cos(0.6t)$
* **Disturbance:** $D(t) = 0.15\sin(20t)$

---

## Time Response & FRF Analysis

Even in the presence of high-frequency disturbance $D(t)$—which effectively acts as measurement noise or model uncertainty—the system's time response and FRF can be computed and plotted:

<p align="center">
  <img width="1078" height="263" alt="Time Response Plot" src="https://github.com/user-attachments/assets/fbe330c5-6f2d-4151-a607-bd5c685a1a33" />
  <br>
  <img width="1084" height="281" alt="image" src="https://github.com/user-attachments/assets/c20a5727-c145-4b6a-b71d-26e1b7decdc9" />
  <img width="1079" height="264" alt="FRF Plot" src="https://github.com/user-attachments/assets/80dbad8f-e0ad-496b-9f67-34c64b54613e" />
</p>
<img width="1078" height="269" alt="image" src="https://github.com/user-attachments/assets/3430fed3-f66c-4e7a-997b-9e2523f77d47" />

Notice how the FRF fluctuates wildly at low frequencies. Because the input signal has very little energy near ω → 0, background noise and disturbances dominate the FRF H(ω). As a result, low-frequency inputs appear to excite the system erratically, though this is purely a mathematical artifact of the estimation.

By analyzing key features of the FRF resonant peak—such as the peak itself $(\omega_{\max}, M)$, the half-power frequencies $(\omega_{1,2}, M/\sqrt{2})$, phase slope, and off-resonance points—the damping ratio and natural frequency can be accurately estimated with minimal uncertainty:

<p align="center">
  <img width="969" height="535" alt="FRF Feature Extraction Illustration" src="https://github.com/user-attachments/assets/8732ce02-4c7a-45c9-ba4b-8d6b148aacb0" />
</p>

---

## Results & Comparison

For this example, the simulation parameters are $d\omega = 0.000375\text{ rad/s}$ with $n_{\text{FFT}} = 16,777,216$.

### Parameter Estimation Summary

| Method | $\omega_n$ (rad/s) | $\zeta$ |
| :--- | :---: | :---: |
| **True Values** | **0.750000** | **0.150000** |
| Peak Magnitude | 0.750576 | 0.150239 |
| Classical Half-Power | 0.768114 | 0.164858 |
| Three-Point Half-Power | 0.750733 | 0.149573 |
| Two-Point Half-Power | 0.749759 | 0.149727 |
| Quality Factor (w/ Phase $\omega_n$) | 0.741928 | 0.152264 |
| Phase | 0.741928 | 0.149555 |
| Unit Slope | 0.754712 | 0.149434 |
| Low-Frequency Curvature | 0.750890 | N/A |
| Distinct-Frequency ($\omega_a, \omega_b$) | 0.744519 | 0.146016 |
| Single-Frequency ($\omega_a$) | 0.750980 | 0.151302 |

### Intermediate Measurements

| Intermediate Quantity | Value | Unit | Used By |
| :--- | :---: | :---: | :--- |
| $M = \max\lvert H \rvert$ | 3.366246 | — | Peak, Half-Power |
| $\omega_{\max}$ | 0.768114 | rad/s | Peak, Half-Power |
| $M/\sqrt{2}$ | 2.380296 | — | Half-Power |
| $\omega_1$ | 0.670272 | rad/s | Half-Power |
| $\omega_2$ | 0.923530 | rad/s | Half-Power |
| $\Delta\omega$ | 0.253259 | rad/s | Half-Power |
| $q = \Delta\omega/(2\omega_{\max})$ | 0.164858 | — | Classical |
| $Q = \lvert H(\omega_{n,\text{phase}}) \rvert$ | 3.283778 | — | Quality Factor |
| $\frac{d(\arg H)}{d\omega}\big\rvert_{\omega_n}$ | -9.012325 | s/rad | Phase |
| $Q = \lvert H(\omega_{n,\text{slope}}) \rvert$ | 3.345970 | — | Unit Slope |
| LF Slope | -0.961658 | — | Low-Freq Curvature |
| $\lvert H(\omega_a) \rvert$ | 2.891321 | — | Distinct, Single |
| $\lvert H(\omega_b) \rvert$ | 1.637044 | — | Distinct |
| $S(\omega_a)$ | -2.266074 | — | Single |
