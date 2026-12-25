/-
  RKR Medical — Self-Certifying Lean 4 Proof for Crohn's / IBD Anti-TNF Non-Response
  Clinical Trials:
    1. GSE16879 (Arijs et al., Gut 2009 / IBD 2010, GPL570): 61 pre-treatment IBD patients
       - Crohn's Colitis (CDc): 19 patients (7 NR, 12 R)
       - Crohn's Ileitis (CDi): 18 patients (10 NR, 8 R)
       - Ulcerative Colitis (UC): 24 patients (16 NR, 8 R)
    2. GSE12251 (ACT1 clinical trial, GPL570, BLIND external): 23 pre-treatment patients (11 NR, 12 R)
    3. GSE73661 (Infliximab arm, GPL6244, BLIND cross-platform): 23 pre-treatment patients (15 NR, 8 R)

  100% Self-Certifying: Lean 4 executes all 5 equal-weight biomarker panels (0 fitted weights)
  directly on the embedded raw NCBI GEO 107-patient expression matrices (10^-3 log2 units)
  and proves exact integer Mann-Whitney U (2 * U) ROC-AUC inequalities by kernel reduction.

  Bare Lean 4 v4.33.1: no Mathlib, no sorry, no native_decide, zero warnings.
  Copyright (c) 2026 Ravipati Ajay Kumar, RKR Networks LLP. MIT License.
-/

namespace RKRCrohnsAntiTNF

/-- Exact element lookup with default 0. -/
def getInt (xs : List Int) (i : Nat) : Int :=
  match xs.drop i with
  | x :: _ => x
  | [] => 0

/-- Equal-weight (0 fitted weights) panel score executed directly on a patient's gene vector. -/
def scorePatient (geneIdxs : List Nat) (patient : List Int) : Int :=
  geneIdxs.foldl (fun acc g => acc + getInt patient g) 0

def scoreCohort (geneIdxs : List Nat) (mat : List (List Int)) : List Int :=
  mat.map (scorePatient geneIdxs)

/-- Exact integer 2 * Mann-Whitney U statistic for ROC-AUC:
    2 points per concordant (NR > R) pair, 1 point per tie, 0 per discordant pair.
    Exact ROC-AUC = rocAuc2Num / (2 * N_NR * N_R). -/
def pairPts (p n : Int) : Nat :=
  if p > n then 2 else if p == n then 1 else 0

def countVsNegs (p : Int) : List Int -> Nat
  | [] => 0
  | n :: ns => pairPts p n + countVsNegs p ns

def sumPosVsNegs : List Int -> List Int -> Nat
  | [], _ => 0
  | p :: ps, negs => countVsNegs p negs + sumPosVsNegs ps negs

def splitPosNeg : List Bool -> List Int -> List Int × List Int
  | [], _ => ([], [])
  | _, [] => ([], [])
  | b :: bs, s :: ss =>
      let (ps, ns) := splitPosNeg bs ss
      if b then (s :: ps, ns) else (ps, s :: ns)

def rocAuc2Num (labels : List Bool) (scores : List Int) : Nat :=
  let (ps, ns) := splitPosNeg labels scores
  sumPosVsNegs ps ns

def evalPanel2U (geneIdxs : List Nat) (labels : List Bool) (mat : List (List Int)) : Nat :=
  rocAuc2Num labels (scoreCohort geneIdxs mat)

/-- Exact cross-multiplied 3-trial mean AUC numerator (scaled by 3 * 1848 * 264 * 240). -/
def mean3Scaled (u16 u12 u73 : Nat) : Nat :=
  u16 * (264 * 240) + u12 * (1848 * 240) + u73 * (1848 * 264)

-- Gene column order (0..11):
-- 0:TNFRSF11B, 1:STC1, 2:PTGS2, 3:IL13RA2, 4:IL11, 5:TNFAIP6,
-- 6:S100A8, 7:G0S2, 8:S100A9, 9:OSM, 10:TREM1, 11:MMP1
def rkrCD5    : List Nat := [7, 3, 11, 6, 1]
def arijs2009 : List Nat := [0, 1, 2, 3, 4]
def arijs2010 : List Nat := [5, 6, 4, 7, 8]
def west2017  : List Nat := [9]
def gaujoux19 : List Nat := [10]

-- Raw NCBI GEO pre-treatment patient labels (true = Non-Responder, false = Responder)
def yCDc : List Bool := [false, false, false, false, false, false, false, false, false, false, false, false, true, true, true, true, true, true, true]
def yCDi : List Bool := [false, false, false, false, false, false, false, false, true, true, true, true, true, true, true, true, true, true]
def yUC  : List Bool := [false, false, false, false, false, false, false, false, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true]
def yCD  : List Bool := yCDc ++ yCDi
def y16  : List Bool := yUC ++ yCD
def y12  : List Bool := [false, true, false, false, false, true, true, true, false, false, false, false, true, false, false, true, true, true, true, true, false, false, true]
def y73  : List Bool := [true, true, true, true, true, true, false, true, false, true, true, false, true, true, true, false, false, false, false, true, false, true, true]

-- Raw NCBI GEO pre-treatment expression matrices (10^-3 log2 units)
def matCDc : List (List Int) :=
  [
    [6162, 6788, 6458, 5855, 1070, 5520, 9148, 7097, 6835, 4121, 1000, 10174],
    [7052, 6274, 5904, 4959, 3420, 6492, 8027, 7573, 8344, 1536, 4644, 11374],
    [5615, 7655, 8674, 5000, 4644, 5533, 9770, 7894, 8086, 5792, 4771, 10205],
    [7039, 6426, 6498, 2459, 5109, 6318, 9630, 7754, 8513, 1433, 5975, 9798],
    [6503, 6156, 6501, 6304, 6528, 7954, 10128, 8039, 8213, 4113, 5389, 12076],
    [6433, 5931, 6208, 5892, 4336, 6706, 10324, 7875, 8462, 4888, 4873, 9151],
    [7350, 7223, 8772, 5830, 6073, 7280, 10018, 8253, 8833, 4399, 5508, 11307],
    [7065, 6311, 6073, 848, 5057, 6284, 9922, 8123, 8437, 5354, 4492, 10242],
    [6487, 5501, 6797, 5539, 3963, 6100, 8969, 7202, 8451, 1000, 3121, 8875],
    [7305, 6379, 7062, 5542, 7075, 7808, 10824, 7865, 9138, 5036, 5558, 12453],
    [6379, 6085, 6552, 1433, 138, 5053, 7237, 7077, 9156, 2485, 1766, 9251],
    [6847, 6495, 6513, 6793, 4293, 5022, 9436, 7370, 9796, 3070, 6657, 10390],
    [8796, 8303, 10382, 8751, 9038, 9305, 12636, 9849, 10859, 7955, 7650, 12811],
    [9561, 8425, 10248, 7648, 8387, 10562, 13342, 10229, 12798, 7976, 9494, 13130],
    [7867, 7859, 9613, 8419, 8614, 11419, 13329, 10679, 12028, 7721, 9450, 13646],
    [7350, 6810, 9432, 6968, 7131, 10452, 12728, 9556, 10791, 6016, 5800, 12896],
    [8875, 8142, 9407, 8528, 8316, 9521, 12843, 10069, 11005, 8242, 8263, 12872],
    [8266, 9007, 10689, 9380, 8420, 9700, 13330, 11635, 11788, 8781, 9261, 13250],
    [6689, 7637, 9658, 7233, 8048, 10073, 10775, 9671, 9621, 4104, 6752, 13794]
  ]

def matCDi : List (List Int) :=
  [
    [5858, 3322, 4678, 3036, 0, 3070, 8569, 7059, 6986, 3573, 5240, 10443],
    [6498, 6363, 7906, 6756, 7174, 5888, 10123, 7987, 8677, 4498, 5825, 12317],
    [7122, 6329, 8512, 7256, 7745, 8919, 12233, 9718, 10132, 6901, 7699, 12968],
    [6767, 5755, 7420, 5092, 4350, 5943, 10844, 8989, 9108, 6174, 6142, 11159],
    [6053, 4440, 4062, 848, 3667, 4959, 6217, 6399, 5333, 3689, 2036, 6538],
    [6020, 4517, 5511, 3472, 485, 6053, 8848, 7902, 7391, 2807, 3609, 9389],
    [7103, 5469, 7705, 5044, 5758, 8226, 9055, 8154, 7933, 3818, 766, 11338],
    [6609, 6573, 9058, 7345, 7844, 10254, 12677, 10366, 10467, 6728, 8369, 11696],
    [6389, 7741, 8167, 6959, 6441, 7842, 11023, 8909, 9151, 4897, 4931, 11596],
    [6495, 5952, 5938, 5725, 5647, 7217, 11483, 8309, 10042, 5133, 6604, 12363],
    [7169, 6451, 7186, 6695, 6771, 7882, 11048, 8666, 8964, 4792, 7493, 11404],
    [5863, 6238, 7817, 6170, 6111, 7132, 9931, 9194, 7965, 5840, 5763, 11476],
    [7373, 6068, 6588, 5652, 6031, 5714, 8716, 7860, 7027, 4129, 3700, 11325],
    [6966, 6607, 9127, 7244, 7750, 8030, 13016, 9599, 10639, 7988, 8225, 13094],
    [6624, 6248, 6062, 7206, 5675, 6343, 11234, 7695, 9545, 4446, 6991, 12223],
    [7612, 8880, 10537, 7047, 9260, 8833, 12105, 10601, 10753, 8001, 8536, 13451],
    [8818, 7930, 11567, 9208, 9243, 10695, 14253, 11861, 13110, 10060, 10182, 13882],
    [9321, 9429, 11417, 9108, 10465, 10441, 13752, 11591, 12972, 9543, 9302, 13596]
  ]

def matUC : List (List Int) :=
  [
    [5174, 5947, 6007, 5236, 3000, 4209, 9535, 7555, 9116, 5271, 4420, 9042],
    [6798, 7555, 8251, 6506, 6394, 8994, 12658, 10188, 11326, 8106, 8129, 12687],
    [5489, 6329, 5687, 4567, 3104, 1536, 8850, 6891, 8479, 4632, 3446, 9802],
    [7103, 6133, 7505, 5158, 5624, 7111, 12594, 8539, 9926, 6280, 6009, 9203],
    [7632, 7091, 8053, 6642, 4603, 6162, 9973, 7095, 9240, 5998, 4498, 9989],
    [7122, 7465, 8539, 6349, 6945, 6874, 10104, 8231, 8884, 6385, 5895, 11369],
    [6430, 6311, 6691, 5336, 2379, 7413, 11135, 8369, 9803, 5868, 7012, 10723],
    [5752, 6885, 7139, 5420, 4358, 5182, 8151, 7711, 8528, 4921, 5382, 8799],
    [8722, 8782, 11023, 9172, 9561, 9720, 13970, 10552, 12461, 8507, 8031, 12760],
    [6976, 8348, 7409, 8746, 6280, 6347, 9980, 8573, 9585, 5240, 4935, 10443],
    [7296, 8856, 10044, 8653, 9766, 8309, 11985, 9175, 11193, 6513, 7471, 12761],
    [9465, 9807, 10085, 8577, 9178, 7754, 11692, 9592, 10159, 7069, 7228, 12504],
    [8212, 7875, 9892, 8097, 7645, 8649, 12406, 9300, 10149, 7326, 7346, 11984],
    [7750, 9075, 9457, 7885, 9011, 9981, 12825, 9605, 11363, 7205, 8419, 13583],
    [6670, 6941, 8519, 7190, 6358, 6267, 10251, 7831, 10601, 6049, 5326, 10435],
    [6138, 6111, 6166, 5392, 2655, 6756, 11472, 8587, 10336, 5527, 6423, 7947],
    [10059, 9850, 12079, 9404, 10147, 9737, 13478, 11218, 12520, 9521, 9675, 12806],
    [10184, 9008, 11094, 8116, 9597, 10384, 12899, 10708, 11147, 8778, 8935, 13078],
    [9338, 8184, 9472, 8858, 8119, 9578, 12381, 8984, 10789, 6285, 7523, 13392],
    [8597, 7988, 10448, 8346, 8837, 8791, 12774, 10796, 10958, 8679, 8221, 12782],
    [6984, 8283, 10621, 7170, 8941, 10790, 13458, 10804, 11752, 8815, 8980, 13600],
    [6735, 7672, 8649, 7313, 6174, 7379, 10487, 8676, 9498, 4931, 5678, 10970],
    [6955, 5692, 6225, 6040, 5318, 4154, 9321, 7498, 10130, 4453, 5125, 8941],
    [8827, 9037, 10561, 8701, 8973, 7013, 12370, 9356, 10796, 6595, 7728, 12631]
  ]

def matCD : List (List Int) := matCDc ++ matCDi
def mat16 : List (List Int) := matUC ++ matCD

def mat12 : List (List Int) :=
  [
    [8255, 8280, 9163, 8897, 7934, 7538, 13935, 10543, 12097, 8366, 8780, 12786],
    [9608, 9397, 9636, 9468, 7482, 10808, 14460, 11414, 12946, 8675, 9614, 13729],
    [8258, 8230, 9159, 8317, 4289, 7168, 12380, 9964, 10843, 5975, 6078, 11584],
    [8812, 7985, 9554, 7558, 5231, 8454, 14172, 10389, 12516, 8457, 8287, 11278],
    [9297, 9362, 10058, 10255, 8164, 8406, 14187, 10745, 12342, 8519, 8799, 12082],
    [12241, 11522, 13191, 11543, 11339, 11004, 15168, 13422, 14720, 11515, 11956, 14334],
    [11328, 10678, 11229, 9347, 8099, 10369, 14923, 12565, 13703, 9853, 10720, 12600],
    [11432, 10947, 11405, 10130, 9609, 11869, 14785, 12307, 13994, 9324, 10234, 14197],
    [8798, 8753, 9221, 6048, 5327, 8230, 13005, 9592, 11614, 8346, 8708, 10891],
    [8641, 8555, 8739, 8648, 3639, 8103, 13152, 9602, 11429, 7400, 8120, 13104],
    [9651, 9536, 8442, 5781, 5079, 7015, 8104, 8793, 7091, 5995, 5235, 11104],
    [10727, 10282, 9976, 10092, 8792, 8836, 13371, 9983, 11476, 8556, 8036, 13006],
    [12084, 11795, 13580, 11619, 12392, 11532, 15578, 13661, 15114, 11852, 10879, 14894],
    [8243, 9021, 9193, 8187, 4007, 7285, 12748, 10303, 12190, 8249, 7717, 11867],
    [8459, 8492, 9168, 8045, 4343, 8938, 13495, 9518, 12366, 7710, 8607, 10982],
    [11257, 10393, 13840, 12268, 12758, 11395, 16331, 13845, 15422, 11843, 12466, 13423],
    [10464, 10326, 13511, 10742, 10825, 13015, 15403, 14667, 15030, 13004, 13291, 14599],
    [9903, 11094, 11584, 9250, 9482, 9675, 14352, 11756, 12428, 9174, 9774, 9489],
    [10756, 10277, 13112, 8702, 10154, 11419, 15465, 13972, 15080, 12282, 12300, 14064],
    [10702, 10210, 10429, 10162, 8253, 8227, 14195, 11277, 12520, 9760, 9329, 12283],
    [9613, 9664, 9964, 8615, 7087, 10478, 14978, 11357, 14301, 8816, 9304, 12121],
    [8303, 9026, 10036, 5794, 5943, 7227, 11243, 9195, 10012, 7937, 6078, 11400],
    [9733, 10030, 10348, 8985, 6703, 9850, 14372, 11951, 12949, 9465, 9711, 12980]
  ]

def mat73 : List (List Int) :=
  [
    [8929, 9252, 10270, 7388, 8166, 8218, 9560, 9540, 8576, 7803, 8175, 11371],
    [8266, 7530, 9731, 6934, 7532, 8565, 10018, 9825, 9189, 8444, 8081, 10380],
    [7345, 8525, 9694, 5933, 8075, 9840, 10506, 9527, 9684, 7712, 8334, 12098],
    [7130, 6698, 8799, 5612, 7203, 5924, 8227, 8540, 8746, 7183, 6752, 9618],
    [7094, 5976, 7161, 4646, 6485, 6535, 8971, 8568, 8508, 6613, 6535, 7700],
    [9315, 9469, 11562, 7941, 8893, 9788, 11222, 10977, 10654, 10301, 9904, 11785],
    [7606, 7166, 9151, 5606, 7005, 8630, 10101, 9927, 9660, 8729, 8808, 11110],
    [9454, 8376, 10895, 6731, 8591, 9812, 10419, 10338, 9644, 9486, 9201, 11923],
    [6345, 6228, 7260, 4708, 6842, 4945, 7244, 7878, 7759, 6662, 6081, 8870],
    [8411, 7783, 9759, 6659, 8153, 9161, 10010, 9278, 9356, 7724, 8362, 12391],
    [7899, 7566, 10379, 6576, 8257, 8084, 10154, 10490, 9682, 9764, 9000, 11731],
    [6864, 7596, 9885, 5249, 8298, 9645, 10626, 10281, 10024, 9193, 8798, 12030],
    [7432, 6978, 8776, 5682, 7315, 6967, 8463, 9037, 8843, 7669, 6865, 10142],
    [7873, 8545, 10770, 7305, 8399, 8829, 11234, 10600, 10571, 9698, 9316, 11441],
    [7064, 5899, 7051, 4718, 6566, 5301, 7593, 8029, 8404, 6349, 6253, 8276],
    [7033, 6261, 7927, 4936, 6880, 6574, 9514, 8482, 8710, 7136, 6775, 8454],
    [7283, 6893, 8569, 5503, 6840, 5862, 8280, 8171, 8217, 6759, 6724, 9129],
    [6981, 6622, 8425, 5179, 7473, 6541, 7966, 8500, 8045, 6975, 6813, 10107],
    [6650, 5776, 7219, 4128, 7052, 7263, 8613, 8781, 8162, 6864, 6908, 9372],
    [8283, 8822, 10243, 7330, 8306, 7804, 9963, 9221, 9245, 7827, 8074, 11461],
    [6924, 5865, 7336, 4439, 6871, 4959, 7073, 7859, 7837, 6251, 5845, 7724],
    [7642, 7450, 7677, 7450, 7313, 6143, 8140, 8708, 7775, 6748, 6915, 9702],
    [7834, 8177, 10036, 6915, 8672, 7666, 9342, 9600, 8968, 7687, 7745, 11405]
  ]

-- 1. Cohort cardinalities (107 total pre-treatment human patients across 3 clinical trials)
theorem cohort_sizes :
    yCDc.length = 19 ∧ yCDi.length = 18 ∧ yCD.length = 37 ∧
    yUC.length = 24 ∧ y16.length = 61 ∧ y12.length = 23 ∧ y73.length = 23 ∧
    y16.length + y12.length + y73.length = 107 := by
  decide

-- 2. Crohn's Colitis (GSE16879 CDc, n = 19): RKR-CD5 achieves exact 100% separation (168/168)
theorem crohns_colitis_perfect_auc :
    evalPanel2U rkrCD5 yCDc matCDc = 168 := by
  decide

-- 3. Crohn's Ileitis (GSE16879 CDi, n = 18): RKR-CD5 strictly beats ALL 4 published biomarkers
theorem crohns_ileitis_beats_all_4_published :
    evalPanel2U rkrCD5 yCDi matCDi = 130 ∧
    evalPanel2U arijs2009 yCDi matCDi < evalPanel2U rkrCD5 yCDi matCDi ∧
    evalPanel2U arijs2010 yCDi matCDi < evalPanel2U rkrCD5 yCDi matCDi ∧
    evalPanel2U west2017  yCDi matCDi < evalPanel2U rkrCD5 yCDi matCDi ∧
    evalPanel2U gaujoux19 yCDi matCDi < evalPanel2U rkrCD5 yCDi matCDi := by
  decide

-- 4. All Crohn's Disease (GSE16879 CD = CDc + CDi, n = 37): RKR-CD5 strictly beats ALL 4 published
theorem crohns_all_beats_all_4_published :
    evalPanel2U rkrCD5 yCD matCD = 638 ∧
    evalPanel2U arijs2009 yCD matCD < evalPanel2U rkrCD5 yCD matCD ∧
    evalPanel2U arijs2010 yCD matCD < evalPanel2U rkrCD5 yCD matCD ∧
    evalPanel2U west2017  yCD matCD < evalPanel2U rkrCD5 yCD matCD ∧
    evalPanel2U gaujoux19 yCD matCD < evalPanel2U rkrCD5 yCD matCD := by
  decide

-- 5. Full GSE16879 IBD cohort (n = 61): RKR-CD5 strictly beats ALL 4 published biomarkers
theorem gse16879_all_beats_all_4_published :
    evalPanel2U rkrCD5 y16 mat16 = 1688 ∧
    evalPanel2U arijs2009 y16 mat16 < evalPanel2U rkrCD5 y16 mat16 ∧
    evalPanel2U arijs2010 y16 mat16 < evalPanel2U rkrCD5 y16 mat16 ∧
    evalPanel2U west2017  y16 mat16 < evalPanel2U rkrCD5 y16 mat16 ∧
    evalPanel2U gaujoux19 y16 mat16 < evalPanel2U rkrCD5 y16 mat16 := by
  decide

-- 6. BLIND external ACT1 clinical trial (GSE12251, n = 23): RKR-CD5 strictly beats Arijs 2009 & 2010
theorem blind_gse12251_beats_both_arijs :
    evalPanel2U rkrCD5 y12 mat12 = 258 ∧
    evalPanel2U arijs2009 y12 mat12 < evalPanel2U rkrCD5 y12 mat12 ∧
    evalPanel2U arijs2010 y12 mat12 < evalPanel2U rkrCD5 y12 mat12 := by
  decide

-- 7. BLIND cross-platform clinical trial (GSE73661, GPL6244, n = 23): RKR-CD5 beats Arijs 2010, West 2017, Gaujoux 2019
theorem blind_gse73661_beats_3_of_4 :
    evalPanel2U rkrCD5 y73 mat73 = 198 ∧
    evalPanel2U arijs2010 y73 mat73 < evalPanel2U rkrCD5 y73 mat73 ∧
    evalPanel2U west2017  y73 mat73 < evalPanel2U rkrCD5 y73 mat73 ∧
    evalPanel2U gaujoux19 y73 mat73 < evalPanel2U rkrCD5 y73 mat73 := by
  decide

-- 8. Master Theorem: 3-Trial Mean ROC-AUC across all 107 patients strictly beats ALL 4 published biomarkers
theorem three_trial_mean_auc_beats_all_4_published :
    let mRKR := mean3Scaled (evalPanel2U rkrCD5 y16 mat16) (evalPanel2U rkrCD5 y12 mat12) (evalPanel2U rkrCD5 y73 mat73)
    let mA09 := mean3Scaled (evalPanel2U arijs2009 y16 mat16) (evalPanel2U arijs2009 y12 mat12) (evalPanel2U arijs2009 y73 mat73)
    let mA10 := mean3Scaled (evalPanel2U arijs2010 y16 mat16) (evalPanel2U arijs2010 y12 mat12) (evalPanel2U arijs2010 y73 mat73)
    let mW17 := mean3Scaled (evalPanel2U west2017 y16 mat16) (evalPanel2U west2017 y12 mat12) (evalPanel2U west2017 y73 mat73)
    let mG19 := mean3Scaled (evalPanel2U gaujoux19 y16 mat16) (evalPanel2U gaujoux19 y12 mat12) (evalPanel2U gaujoux19 y73 mat73)
    mA09 < mRKR ∧ mA10 < mRKR ∧ mW17 < mRKR ∧ mG19 < mRKR := by
  decide

end RKRCrohnsAntiTNF

#print axioms RKRCrohnsAntiTNF.crohns_all_beats_all_4_published
#print axioms RKRCrohnsAntiTNF.crohns_ileitis_beats_all_4_published
#print axioms RKRCrohnsAntiTNF.three_trial_mean_auc_beats_all_4_published
