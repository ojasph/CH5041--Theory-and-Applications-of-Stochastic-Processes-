# 🧫 CH5041 Theory and Applications of Stochastic Processes Project 

This repository contains MATLAB implementations for modeling the **evolution of antibiotic-resistant bacteria in river environments**, as part of the CH5041 course project on **Stochastic Processes in Chemical Engineering**.

## 📘 Project Overview

This project simulates the stochastic evolution of two bacterial populations:

- **RS (Resistant-Sensitive)**  
- **RI (Resistant-Intermediate)**  

The core objective is to model the **random fluctuations in bacterial populations over time** due to biological processes (birth, death, resistance transfer) using **discrete-state stochastic methods**.

---

## 🛠️ Key Methods Implemented

### 1. 🧮 Chemical Master Equation (CME)
- Solved using **Euler forward discretization**.
- Models the time evolution of the probability distribution of population states.

### 2. ⏱ Gillespie’s Stochastic Simulation Algorithm (SSA)
- Exact stochastic trajectory simulation.
- Captures **event-driven randomness** of biochemical reactions in small populations.

### 3. 📊 Ensemble Statistics
- Multiple SSA realizations were used to calculate:
  - **Mean population trajectories**
  - **Variance in resistance spread**
  - **Probability distributions over time**

---

## 📁 File Structure

```plaintext
.
├── README.md                            # Project documentation
├── CH22B007_CH5041_Report.pdf           # Contains the report containing details of the project
├── Delay_differential_equation.m        # implements delay differential equations
├── Gilliespie_SSA.m                     # Gillespie SSA implementation
├── LMS_paper_replicated.m               # Replication of the paper by Lawrence, Mummert and Somerville
├── Markov_Langevin.m                    # Markov Chain and Langevin dynamics equations implemented
├── birth_and_death_modelling.m          # population modelling
├── gillespie_time.m                     # Gillespie algorithm for time simulation
├── master_eqn.m                         # Master Equation for simplified system implementation
└── stochastic_switching.m               # Stochastic switching algorithm implementation
