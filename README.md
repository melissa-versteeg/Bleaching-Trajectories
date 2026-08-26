Title: 		Mutualist identity predicts host resistance and recovery during a marine heatwave.
Authors: 	Melissa A. Versteeg, Chancey MacDonald, Isabel Smallegange, Nadia Santodomingo, Theresa Rueger.

[Access this dataset on Github](https://github.com/melissa-versteeg/Bleaching-Trajectories.git)

The dataset (Bleaching Trajectories) contains the data, script, and descriptions underlying the analysis of host and mutualistic resident species effects on bleaching trajectories of magnificent sea anemones.  

We have included the annotated R code for the Bayesian models developed to test independent effects of depth, anemone size, mutualistic partner identity, and their interactions on bleaching responses. The code includes their respective model fit checks and plots, as well as all code related to the figures included in this study. 

Data was collected over 3 lunar months, spanning April - July 2023 (study period: 75 days), in Kimbe Bay, Papua New Guinea (5°30’S, 150°05’E).


- Bleaching Trajectories.xlsx includes the variables needed to conduct the analyses presented in this study. The dataset is available as an excel workbook and csv file. Data observations are presented in tab 1 ("Data") and variable descriptions and measurement units are found in tab 2 ("Variables"). Variables include:

ID- 		        Unique identifier of individual sea anemones.
Reef- 		      Categorical location reference. Identifier nesting structure of anemones per reef site.	
Anemone_Depth-	Water depth at the level of the anemone oral disc, in meters (m).
Species- 	      Categorisation of the identity of the mutualistic resident species (A. perideraion or A. percula).
Startsize- 	    Anemone size estimate using oral disc area calculation, in meters square(m2).
Anem_Mean- 	    Average water temperature at each individual anemone during study period, in degrees Celsius (°C).
Lat- 		        Latitude measure of spatial location of individual sea anemone, used to define microclusters.	
Lon- 		        Longitudinal measure of spatial location of individual sea anemone, used to define microclusters.	
Microcluster- 	Spatial categorisation to identify spatially nested neighbourhoods within reef sites. 
StartColour- 	  Anemone colouration score at the start of the study, measured with Coral Watch Colour Charts.
EndColour-	    Anemone colouration score by the end of the study, measured with Coral Watch Colour Charts.
ChangeColour-	  Indication of the colour difference, calculating from the scores at the start and end of the study.
ChangeCat-	    Bleaching trajectory of each anemone throughout the study period. Categories included colour loss (i.e. bleaching), colour stability, or colour gain (i.e. recovery).


-Bleaching Trajectories_code.R has the following sections, with annotation, data manipulation, model code and effect extractions and comparisons:

Libraries: 			                              R studio packages used.
Data: 				                                Data sets, transformations, and data structuring.
Bayesian Models: 		                          Model results, plots, model fit, and effect extractions.
Model 1- Depth and Size: 	                    How the Mutualism Between Anemones and Resident Anemonefish Influences Bleaching Trajectories.

Model 1, Figure 1A: 	                        The predicted probabilities of each bleaching trajectory in response to host size.      
Model 1, Figure 1B: 	                        The paired contrasts of anemone bleaching trajectories in relation to their size.
Model 1, Figure 2A: 	                        The predicted probabilities of each bleaching trajectory in response to host depth.      
Model 1, Figure 2B: 	                        The paired contrasts of anemone bleaching trajectories in relation to their depths.

Model 2- Mutualistic Resident Species: 		    How the Mutualism Between Anemones and Resident Anemonefish Influences Bleaching Trajectories.

Model 2, Figure 3A: 	                        The predicted probabilities of anemone bleaching trajectories in relation to mutualistic resident anemonefish species.    
Model 2, Figure 3B: 	                        The paired contrasts of anemone bleaching trajectories in relation to mutualistic resident anemonefish species.

Model 3- Species x Depth and Species x Size:	How the Mutualism with Resident Anemonefish Interacts with Anemone Traits of Size and Depth, to Influence Bleaching Trajectories.

Model 3, Figure 4A: 	                        The predicted probabilities of anemone bleaching trajectories in relation to the interaction between size and mutualistic resident anemonefish species.  
Model 3, Figure 4B: 	                        The paired contrasts of anemone bleaching trajectories in relation to the interaction between size and mutualistic resident anemonefish (between species).
Model 3, Figure 4C: 	                        The paired contrasts of anemone bleaching trajectories in relation to the interaction between size and mutualistic resident anemonefish (within species).
Model 3, Figure 5A: 	                        The predicted probabilities of anemone bleaching trajectories in relation to the interaction between depth and mutualistic resident anemonefish species.  
Model 3, Figure 5B: 	                        The paired contrasts of anemone bleaching trajectories in relation to the interaction between depth and mutualistic resident anemonefish species (between species).
Model 3, Figure 5C: 	                        The paired contrasts of anemone bleaching trajectories in relation to the interaction between depth and mutualistic resident anemonefish (within species).

