SPOKEN DIGIT RECOGNITION SYSTEM (HMM-BASED)

Project Description:
This project implements a Speech-Based Digit Recognition System (0–9) using Hidden Markov Models (HMM) in C++. It recognizes spoken digits from live microphone input by training statistical models on recorded utterances.

The system is built from scratch (without using ML libraries) to understand the mathematical working of HMMs used in classical speech recognition systems.

---

PROJECT OBJECTIVE

To design and implement a classical speech recognition pipeline using:

* Feature extraction from speech signals
* Statistical modeling using Hidden Markov Models
* Real-time recording using Windows Multimedia API (WINMM)
* Training and recognition without external frameworks

This project demonstrates how early speech recognition systems worked before Deep Learning and strengthens understanding of:

* Pattern Recognition
* Probabilistic Models
* Signal Processing
* Dynamic Programming Algorithms

---

TECHNOLOGIES USED

Language: C++
API: WINMM (Windows Multimedia API) for live audio recording
Platform: Visual Studio
Model: Discrete Hidden Markov Model (HMM)
Data Format: ASCII text observation files

---

ALGORITHMS IMPLEMENTED

HMM1 – Forward Algorithm
Calculates the probability that a given observation sequence belongs to a digit model.
Used during likelihood computation and recognition.

HMM2 – Viterbi Algorithm
Finds the most probable state sequence for a spoken digit.
Used for decoding and determining the best matching digit.

HMM3 – Baum-Welch Algorithm
Used to train the HMM parameters from speech data.
Learns:

* Transition probabilities (A matrix)
* Observation probabilities (B matrix)
* Initial state probabilities (Pi vector)

---

SYSTEM WORKFLOW

1. User records spoken digits through microphone.
2. Audio is converted into feature vectors.
3. Feature vectors are stored as .txt observation files.
4. The system trains one HMM model per digit (0–9).
5. During testing, unknown speech is matched against all trained models.
6. The digit with the highest probability is selected as output.

---

DATASET FORMAT

Training files follow naming convention:

<RollNo>*E*<Digit>_<Utterance>.txt

Example:
254101018_E_0_23.txt

Each file contains observation sequences extracted from recorded speech.

---

BUILD INSTRUCTIONS

Requirements:

* Windows OS
* Visual Studio with C++ support
* WINMM library enabled

Steps to Run:

1. Clone the repository.
2. Open the project in Visual Studio.
3. Ensure WINMM is linked using:
   #pragma comment(lib, "winmm.lib")
4. Build and Run the solution.

---

PROGRAM OPTIONS

1. Record Training Data
2. Train HMM Models
3. Test / Recognize Digit
4. Exit

---

KEY LEARNING OUTCOMES

* Practical implementation of Hidden Markov Models
* Understanding of training vs recognition phases
* Speech processing without external libraries
* Insight into classical Automatic Speech Recognition systems

---


---

AUTHOR

Isha Jain
B.Tech Computer Engineering
Focused on Machine Learning Foundations and System-Level AI Implementations.
