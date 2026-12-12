
## analysis notebooks

The pipelines in src/pipelines/ dat omics data retrieval, integration, and analysis.
 - source data:
  PDB: protein structures
  UniProt: protein annotations.
 - output results: SQL tables, and local analysis output/pdb
 - Do statistical analysis on output results showing biological significance
 - Create some notebooks in docs/. 
   Organize notebooks by omics data functions.
   draw figures and export them to png
   export statistical data in csv that are ready for further analysis
   draw flowchart of workflow in a separate notebook. 


   ## organize source code
  Source code and scripts are organized in bioomics/. 
   - Follow this architure, reorganize scripts path, file_name, coding etc.
  - Reorganize the key-values defined by variable pool in app/main.py
  - Reogranize those SQL statements in pipelines/create/
  - Reogranize pipelines in pipelines/
  - recorganize bash command and scripts in bin/


## organize bash scripts and commands
 - Organize scripts following the structures in src/pipelines 
 - organize thosee commands order in each script
 - Usually one database one bash script.
 - Show scripts dependencies by numbering or something approach.