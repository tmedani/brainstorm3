# Where to find the information

**In this order**
1. The tutorial page of the topic: order of the steps, choice of the parameters.
2. The source code: the only reference for the names of the functions and the options.
3. The scripts shared by the users: https://github.com/brainstorm-tools/bst-users
4. The forum, for the error messages: https://neuroimage.usc.edu/forums. The old answers can be outdated: check them in the code.

Give to the user the page or the file that you used. Never invent a page, a topic of the forum or a publication.

## Order of an analysis (introduction tutorials)
1. Create the protocol, import the anatomy
2. Link the recordings, register the sensors with the MRI
3. Review the recordings, read the events, correct the delays
4. Power spectrum, filters, bad channels, artifacts
5. Import the epochs, average
6. Head model, noise covariance, sources, scouts
7. Time-frequency, differences, statistics

## Tutorial pages
Address: `https://neuroimage.usc.edu/brainstorm/` followed by the name of the page.

| Topic | Pages |
|---|---|
| Start | `Introduction`, `Installation`, `Tutorials`, `Tutorials/Plugins`, `Tutorials/KnownBugs`, `Updates`, `CiteBrainstorm` |
| Introduction 1–7 | `Tutorials/CreateProtocol`, `Tutorials/ImportAnatomy`, `Tutorials/ExploreAnatomy`, `Tutorials/ChannelFile`, `Tutorials/ReviewRaw`, `Tutorials/MultipleWindows`, `Tutorials/EventMarkers` |
| Introduction 8–14 | `Tutorials/StimDelays`, `Tutorials/PipelineEditor`, `Tutorials/ArtifactsFilter`, `Tutorials/BadChannels`, `Tutorials/ArtifactsDetect`, `Tutorials/ArtifactsSsp`, `Tutorials/BadSegments` |
| Introduction 15–19 | `Tutorials/Epoching`, `Tutorials/Averaging`, `Tutorials/ExploreRecordings`, `Tutorials/Colormaps`, `Tutorials/ChannelClusters` |
| Introduction 20–23 | `Tutorials/HeadModel`, `Tutorials/NoiseCovariance`, `Tutorials/SourceEstimation`, `Tutorials/Scouts` |
| Introduction 24–28 | `Tutorials/TimeFrequency`, `Tutorials/Difference`, `Tutorials/Statistics`, `Tutorials/Workflows`, `Tutorials/Scripting` |
| Example datasets | `Tutorials/Epilepsy`, `Tutorials/ECoG`, `Tutorials/VisualSingle`, `Tutorials/VisualGroup`, `Tutorials/PhantomCtf`, `Tutorials/PhantomElekta`, `Tutorials/RestingOmega`, `Tutorials/CorticomuscularCoherence`, `Tutorials/HCP-MEG`, `Tutorials/TutMindNeuromag`, `Tutorials/Yokogawa`, `Tutorials/MedianNerveCtf`, `Tutorials/NIRSTORM`, `Tutorials/NIRS_Optimal_montage` |
| Anatomy | `CoordinateSystems`, `Tutorials/SegCAT12`, `Tutorials/LabelFreeSurfer`, `Tutorials/SegBrainSuite`, `Tutorials/SegBrainVisa`, `Tutorials/SegFastSurfer`, `Tutorials/SegCIVET`, `Tutorials/DefaultAnatomy`, `Tutorials/TutWarping`, `Tutorials/CoregisterSubjects`, `Tutorials/TutDigitize`, `Tutorials/TutDigitize3dScanner`, `Tutorials/TutRealtime`, `Tutorials/HeadMotion`, `Tutorials/ResectionIdentification` |
| Recordings | `Tutorials/MontageEditor`, `Tutorials/SSPCookbook`, `Tutorials/MovementDetect`, `Tutorials/EyetrackSynchro`, `MnePython` |
| Scripting / export | `Tutorials/TutUserProcess`, `Tutorials/Plotly`, `ExportSpm8`, `ExportSpm12`, `ExportBids` |
| Advanced sources | `Tutorials/TutVolSource`, `Tutorials/DeepAtlas`, `Tutorials/TutBem`, `Tutorials/TutDipScan`, `Tutorials/DipoleFitting`, `Tutorials/TutBEst`, `Tutorials/Beamformers`, `Tutorials/Simulations` |
| FEM | `Tutorials/Duneuro`, `Tutorials/FemMesh`, `Tutorials/FemTensors`, `Tutorials/FemMedianNerveCharm` |
| Signal processing | `Tutorials/Decoding`, `Tutorials/TutPac`, `Tutorials/Resting`, `Tutorials/PLS`, `Tutorials/EZFingerprint`, `Tutorials/Fooof`, `Tutorials/SPRiNT`, `Tutorials/BrainFingerprint` |
| Connectivity | `Tutorials/Connectivity`, `Tutorials/ConnectivityGraph`, `Tutorials/FiberConnectivity`, `GrangerCausality` |
| Electrophysiology | `e-phys/Introduction`, `e-phys/SpikeSorting`, `e-phys/ConvertToBrainstormEvents`, `e-phys/RawToLFP`, `e-phys/functions` |
| sEEG | `seeg/ct2mri`, `seeg/SeegContactLocalization`, `seeg/SeizureFingerprinting`, `Tutorials/AutoContactLocGardel`, `Tutorials/Epileptogenicity` |

## Publications
- Brainstorm: Tadel et al. 2011, doi:10.1155/2011/879716
- Group analysis: Tadel et al. 2019, doi:10.3389/fnins.2019.00076
- Resting state (OMEGA): Niso et al. 2019, doi:10.3389/fnins.2019.00284
- FEM with DUNEuro: Medani et al. 2023, doi:10.1016/j.neuroimage.2022.119851
- Methods: see the page `CiteBrainstorm`
