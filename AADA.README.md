AADA: A Resource for the Differential Analysis of Poly(A) Sites in Alternative Polyadenylation

#Project Overview

AADA is an academic bioinformatics project focused on the differential analysis of polyadenylation (poly(A)) sites in alternative polyadenylation (APA).

The project explores the use of computational methods to analyse differences in proximal and distal poly(A) site selection. It includes a comparative analysis of two R packages, DESeq2 and edgeR, to examine their application in differential analysis.

The project also involved developing a basic web application to make the analysis workflow more accessible to users.

#Objectives

Explore differential analysis of poly(A) sites in alternative polyadenylation.

Compare the analytical approaches of DESeq2 and edgeR.

Examine differences in proximal and distal poly(A) site selection.

Develop a simple graphical interface to support data submission and analysis.

#Technologies and Tools

Technology       Purpose

Python           Application development and workflow integration

Streamlit        Web application and graphical user interface

Pandas           CSV data handling and processing

rpy2             Integration between Python and R

R                Statistical analysis

DESeq2           Differential analysis

edgeR            Differential analysis

#Project Workflow

The application was designed around the following workflow:

Data input: Users upload CSV files through the Streamlit interface.

Data processing: Pandas is used to read, organise and process the input data.

Python–R integration: rpy2 facilitates communication between Python and R.

Differential analysis: R scripts use DESeq2 and edgeR for the comparative analysis.

Results: The workflow supports displaying and downloading analysis results.

My Contribution

I independently developed the basic web application and its graphical interface using Python and Streamlit.

My contributions included:

*Developing the user interface for uploading CSV files.

*Implementing data handling and organisation using Pandas.

*Connecting Python with R using rpy2.

*Integrating the application with the R-based analysis workflow.

*Supporting the presentation and download of analysis results.

The comparative bioinformatics analysis was conducted as part of the wider academic project.

#Repository Structure

AADA/
│
├── README.md
├── Python/
│   └── application files
│
└── R/
    └── analysis scripts

The repository structure may vary depending on the uploaded source files.

#Academic Context

This project was completed as part of my undergraduate degree in Bioinformatics at COMSATS University Islamabad.

It provided practical experience in computational biology, statistical analysis, programming and integrating different tools to support biological research.

#Project Status

Academic undergraduate project. The repository contains the source code associated with the project.
