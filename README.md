# Multi-Microphone Speech Enhancement

This project studies how **multiple microphones can be used to enhance speech signals in noisy environments** using statistical signal processing and beamforming.

For a detailed explanation of the theory, derivations, and experiments, refer to the full report: [Detailed Report](Report.pdf)

## Problem

In real environments, speech recordings are often corrupted by noise. When a speech source is recorded using multiple microphones, each microphone captures a slightly different version of the signal due to propagation delays and noise variations.

By combining information from all microphones, it is possible to suppress noise and obtain a cleaner estimate of the speech signal.

## Dataset

The beamforming experiment uses real multichannel recordings.

Datasets for beamforming available here:

- LOCATA dataset – [link](https://zenodo.org/records/3630471)

This is a **15-microphone DICIT array recording** with a single loudspeaker source sampled at **48 kHz**.

## Deterministic Case

The first part of the project assumes that the speech signal is an **unknown deterministic parameter**.  

Under this assumption, the speech signal is estimated from the microphone observations using statistical estimation techniques. The estimator combines microphone signals while accounting for differences in noise levels across microphones.

The performance is evaluated by studying how the estimation error changes as the **number of microphones increases**. The empirical estimation variance decreases as the number of microphones increases.

## Random Case

Next, the speech signal is modeled as a **random variable** instead of a deterministic parameter.

This leads to the **Linear Minimum Mean Square Error (LMMSE) estimator**, which can be interpreted as a Wiener-type estimator applied to the multichannel observation.

The LMMSE estimator consistently achieves lower estimation variance than the ML estimator, especially when the number of microphones is small.

## Beamforming

To further exploit spatial information, **beamforming techniques** are applied to real multichannel recordings. LOCATA dataset was used in this case.

The **Minimum Variance Distortionless Response (MVDR) beamformer** is used to suppress noise while preserving the speech signal arriving from the desired direction. Beamforming is implemented in the **time–frequency domain**, and the enhanced speech signal is reconstructed in the time domain.

The method achieved about **6 dB SNR improvement** and **≈25 dB noise reduction**, demonstrating effective spatial noise suppression.
