'''
    Author: Antoine Falisse    

    This script formulates and solves a trajectory optimization problem such
    as to generate a three-dimensional muscle-driven predictive simulation of
    human walking.
    
    Associated publications:
        - Falisse et al. (2019a): https://doi.org/10.1098/rsif.2019.0402 
        - Falisse et al. (2019b): https://doi.org/10.1371/journal.pone.0217730
        - Falisse et al. (2022): https://doi.org/10.1371/journal.pone.0256311
        
    Please contact me or submit a github issue if you find bugs or have
    suggestions to improve this script.

    Modified by Seungbin You (2026) for the trunk rotation study: added
    objective terms pelvisRotTerm and GRMzTerm (GRMzMode) and saved ground
    reaction moments and solver statistics; see README.
'''

import os
import casadi as ca
import numpy as np
import copy
import platform

# High-level settings.
# This script includes both code for solving the problem and for processing the
# results. Yet if you solved the optimal control problem and saved the results,
# you might want to latter only load and process the results without re-solving
# the problem. Playing with the settings below allows you to do exactly that.
solveProblem = True # Set True to solve the optimal control problem.
saveResults = True # Set True to save the results of the optimization.
analyzeResults = True # Set True to analyze the results.
loadResults = True # Set True to load the results of the optimization.
writeMotionFiles = True # Set True to write motion files for use in OpenSim GUI
saveOptimalTrajectories = True # Set True to save optimal trajectories

# Select the case(s) for which you want to solve the associated problem(s) or
# process the results. Specify the settings of the case(s) in the
# 'settings' module.
#cases = [str(i) for i in range(0,1)]
import sys
cases = [sys.argv[1]] if len(sys.argv) > 1 else ['0']

# Import settings.
from settings import getSettings   
settings = getSettings()

for case in cases:    
    # %% Settings.    
    ###########################################################################
    # Model settings.
    model = 'Hamner_modified' # default model
    if 'model' in settings[case]:
        model = settings[case]['model']
        
    adjustAchillesTendonStiffness = False # default Achilles tendon stiffness.
    if 'adjustAchillesTendonStiffness' in settings[case]:
        adjustAchillesTendonStiffness = (
            settings[case]['adjustAchillesTendonStiffness'])
        
    withMTP = True # default model includes mtp joints
    if 'withMTP' in settings[case]:
        withMTP = settings[case]['withMTP']
        
    contactConfiguration = 'generic' # default contact configuration
    if 'contactConfiguration' in settings[case]:
        contactConfiguration = settings[case]['contactConfiguration']
    
    dampingMtp = 1.9 # default metatarsophalangeal (MTP) joint damping
    if 'dampingMtp' in settings[case]:
        dampingMtp = settings[case]['dampingMtp']
        
    ###########################################################################
    # Problem formulation settings.
    targetSpeed = 1.33 # default target walking.
    if 'targetSpeed' in settings[case]:
        targetSpeed = settings[case]['targetSpeed']
        
    # By default, we simulate for half a gait cycle. Set to "full" to simulate
    # for a full gait cycle. Simulating for a full gait cycle is useful to
    # the effect of for example asymmetries in muscle path or parameters.
    gaitCycleSimulation = "half" # 
    if 'gaitCycleSimulation' in settings[case]:
        gaitCycleSimulation = settings[case]['gaitCycleSimulation']
        
    guessType = 'hotStart' # default initial guess mode.
    if 'guessType' in settings[case]:
        guessType = settings[case]['guessType']    
    
    # Cost term weights.
    weights = {'metabolicEnergyRateTerm' : 500, # default.
               'activationTerm': 2000,
               'jointAccelerationTerm': 50000,
               'armExcitationTerm': 1000000,
               'passiveTorqueTerm': 1000, 
               'GRMzTerm': 0,
                'pelvisRotTerm': 0,
               'controls': 0.001}
    if 'metabolicEnergyRateTerm' in settings[case]:
        weights['metabolicEnergyRateTerm'] = (
            settings[case]['metabolicEnergyRateTerm'])
    if 'activationTerm' in settings[case]:
        weights['activationTerm'] = (
            settings[case]['activationTerm'])
    if 'jointAccelerationTerm' in settings[case]:
        weights['jointAccelerationTerm'] = (
            settings[case]['jointAccelerationTerm'])
    if 'armExcitationTerm' in settings[case]:
        weights['armExcitationTerm'] = (
            settings[case]['armExcitationTerm'])
    if 'passiveTorqueTerm' in settings[case]:
        weights['passiveTorqueTerm'] = (
            settings[case]['passiveTorqueTerm'])
    if 'controls' in settings[case]:
        weights['controls'] = (
            settings[case]['controls'])
    if 'GRMzTerm' in settings[case]:
        weights['GRMzTerm'] = settings[case]['GRMzTerm']
    if 'pelvisRotTerm' in settings[case]:
        weights['pelvisRotTerm'] = settings[case]['pelvisRotTerm']

    # Proximal-distal gradient on the activation term (0 = original term).
    # Muscle i is weighted by exp(lambda*d_i), normalised to mean 1, with
    # d_i = 0 (trunk), .25 (hip), .5 (knee), .75 (ankle), 1 (toes); see below.
    activationGradient = 0
    if 'activationGradient' in settings[case]:
        activationGradient = settings[case]['activationGradient']

    # Tracking of human pelvis timing relative to the legs (diagnostic).
    # Penalises (q_pel - a*dHF - b*dHF_dot*T/(2*pi))^2, dHF = hip_flexion_r -
    # hip_flexion_l, T = stride period; a, b from the first harmonic of the
    # experimental mean (independent of where the simulated half cycle starts).
    weights['pelvisTrackTerm'] = 0
    # Penalty on the lumbar axial-rotation joint torque (N m)^2, a proxy for
    # torsional load on the lumbar spine (hypothesis: lumbar load limits
    # angular momentum regulation by the trunk).
    weights['lumbarTorqueTerm'] = 0
    if 'lumbarTorqueTerm' in settings[case]:
        weights['lumbarTorqueTerm'] = settings[case]['lumbarTorqueTerm']
    # Free-moment penalty independent of GRMzMode (same definition as
    # GRMzMode 'free'), so it can be combined with the angular-momentum term.
    weights['freeMomentTerm'] = 0
    if 'freeMomentTerm' in settings[case]:
        weights['freeMomentTerm'] = settings[case]['freeMomentTerm']
    # 11-10: torso (thorax+head) yaw stabilisation, (rad/s^2)^2 penalty on
    # d2/dt2 (pelvis_rotation + lumbar_rotation) (approx. global torso yaw).
    weights['torsoYawAccTerm'] = 0
    if 'torsoYawAccTerm' in settings[case]:
        weights['torsoYawAccTerm'] = settings[case]['torsoYawAccTerm']
    # 11-17: lateral-stability (step-time) cost from the linear inverted
    # pendulum: a lateral disturbance of the extrapolated COM grows as
    # exp(w0*t) until the next foot placement, so the expected squared
    # correction per step is proportional to (exp(2*w0*Ts) - 1)/(2*w0)
    # (Ts = step time = finalTime of the half-cycle problem). Added once per
    # step and divided by the distance travelled like the other terms.
    weights['stepStabTerm'] = 0
    if 'stepStabTerm' in settings[case]:
        weights['stepStabTerm'] = settings[case]['stepStabTerm']
    stepStabLength = 0.95
    if 'stepStabLength' in settings[case]:
        stepStabLength = settings[case]['stepStabLength']
    stepStabW0 = np.sqrt(9.81 / stepStabLength)
    if 'pelvisTrackTerm' in settings[case]:
        weights['pelvisTrackTerm'] = settings[case]['pelvisTrackTerm']

    # Linear torsional stiffness of the lumbar rotation joint (N m/rad),
    # added like the passive mtp torque (not penalised in the objective).
    lumbarRotStiffness = 0
    if 'lumbarRotStiffness' in settings[case]:
        lumbarRotStiffness = settings[case]['lumbarRotStiffness']

    # Linear torsional stiffness of both hip rotation joints (N m/rad) about
    # the anatomical neutral (0 rad), added like lumbarRotStiffness
    # (not penalised in the objective). Proxy for capsule/ligament stiffness.
    hipRotStiffness = 0
    if 'hipRotStiffness' in settings[case]:
        hipRotStiffness = settings[case]['hipRotStiffness']
    # Optional slack (deg) for the hip rotation spring: no resistance within
    # +-slack, linear (hipRotStiffness) beyond it, smoothed dead zone.
    hipRotSlack = 0
    if 'hipRotSlack' in settings[case]:
        hipRotSlack = settings[case]['hipRotSlack']
    # Same for both subtalar joints (N m/rad, about 0 rad).
    subtalarStiffness = 0
    if 'subtalarStiffness' in settings[case]:
        subtalarStiffness = settings[case]['subtalarStiffness']

    # Scaling of maximal isometric force for groups of muscles (both sides),
    # e.g. {'glut_med': 0.5, 'glut_min': 0.5}: keys are muscle-name prefixes
    # (side suffix removed). Muscle mass in the metabolic model scales with it.
    muscleStrengthScale = {}
    if 'muscleStrengthScale' in settings[case]:
        muscleStrengthScale = settings[case]['muscleStrengthScale']

    # Fixed stride time (s): final time of the half cycle = strideTime / 2.
    fixedStrideTime = None
    if 'fixedStrideTime' in settings[case]:
        fixedStrideTime = settings[case]['fixedStrideTime']

    # Form of the vertical-axis GRM penalty:
    #   'sum'/'each'               : about the GROUND ORIGIN (frame-dependent; legacy)
    #   'free'                     : true free moment T = (M.F)/(Fy+eps)
    #   'pelvis_sum'/'pelvis_each' : about the pelvis vertical axis (origin-independent)
    GRMzMode = 'sum'
    if 'GRMzMode' in settings[case]:
        GRMzMode = settings[case]['GRMzMode']
    if GRMzMode not in ('sum', 'each', 'free', 'pelvis_sum', 'pelvis_each'):
        raise ValueError(f'Unknown GRMzMode: {GRMzMode}')
    # Fore-aft offset (m, global x) of the reference point of the 'pelvis_*'
    # modes from the pelvis origin; the whole-body centre of mass lies about
    # 0.07 m posterior to the pelvis origin (offset = -0.07). Default 0.
    GRMzRefOffsetX = 0.0
    if 'GRMzRefOffsetX' in settings[case]:
        GRMzRefOffsetX = settings[case]['GRMzRefOffsetX']

    ###########################################################################
    # Numerical settings.
    tol = 3 # default IPOPT convergence tolerance.
    if 'tol' in settings[case]:
        tol = settings[case]['tol']
    
    N = 50 # default number of mesh intervals.
    if 'N' in settings[case]:
        N = settings[case]['N']
        
    d = 3 # default interpolating polynomial order.
    if 'd' in settings[case]:
        d = settings[case]['d']    
    
    nThreads = 15 # default number of threads.
    if 'nThreads' in settings[case]:
        nThreads = settings[case]['nThreads']
    parallelMode = "thread" # only supported mode.
         
    # %% Paths.
    pathMain = os.getcwd()
    pathOpenSimModel = os.path.join(pathMain, 'OpenSimModel')
    pathData = os.path.join(pathOpenSimModel, model)
    pathModelFolder = os.path.join(pathData, 'Model')
    modelName = '{}_scaled'.format(model)
    pathModel = os.path.join(pathModelFolder, modelName + '.osim')
    pathMotionFile4Polynomials = os.path.join(
        pathOpenSimModel, 'templates', 'MuscleAnalysis', 'dummy_motion.mot')
    pathCase = 'Case_' + case    
    pathTrajectories = os.path.join(pathMain, 'Results') 
    pathResults = os.path.join(pathTrajectories, pathCase)
    os.makedirs(pathResults, exist_ok=True)
    
    # %% Model mass.
    # Get model mass.
    loadBodyMass = False
    pathBodyMass = os.path.join(
        pathModelFolder, 'body_mass_{}.npy'.format(modelName))
    if os.path.exists(pathBodyMass):
        loadBodyMass = True
    from muscleData import getBodyMass
    bodyMass = getBodyMass(pathModelFolder, modelName, loadBodyMass)   
    
    # %% Muscles (very messy).
    # This section is very specific to the OpenSim model being used.
    # The list 'muscles' includes all right leg muscles, as well both side
    # trunk muscles.
    muscles = [
        'glut_med1_r', 'glut_med2_r', 'glut_med3_r', 'glut_min1_r', 
        'glut_min2_r', 'glut_min3_r', 'semimem_r', 'semiten_r', 'bifemlh_r',
        'bifemsh_r', 'sar_r', 'add_long_r', 'add_brev_r', 'add_mag1_r',
        'add_mag2_r', 'add_mag3_r', 'tfl_r', 'pect_r', 'grac_r', 
        'glut_max1_r', 'glut_max2_r', 'glut_max3_r', 'iliacus_r', 'psoas_r',
        'quad_fem_r', 'gem_r', 'peri_r', 'rect_fem_r', 'vas_med_r', 
        'vas_int_r', 'vas_lat_r', 'med_gas_r', 'lat_gas_r', 'soleus_r',
        'tib_post_r', 'flex_dig_r', 'flex_hal_r', 'tib_ant_r', 'per_brev_r',
        'per_long_r', 'per_tert_r', 'ext_dig_r', 'ext_hal_r', 'ercspn_r', 
        'intobl_r', 'extobl_r', 'ercspn_l', 'intobl_l', 'extobl_l']
    rightSideMuscles = muscles[:-3]
    leftSideMuscles = [muscle[:-1] + 'l' for muscle in rightSideMuscles]
    bothSidesMuscles = leftSideMuscles + rightSideMuscles
    leftTrunkMuscles = muscles[-3:]
    rightTrunkMuscles = muscles[-6:-3]
    trunkMuscles = leftTrunkMuscles + rightTrunkMuscles
    nMuscles = len(bothSidesMuscles)
    nSideMuscles = len(rightSideMuscles)

    # Proximal-distal level of each muscle: most distal joint crossed, from
    # the 'spanning' information of the polynomial approximations
    # (e.g. tfl, sartorius, gracilis -> knee; gastrocnemii -> ankle).
    muscleLevel = {
        0.0:  ['ercspn', 'intobl', 'extobl'],
        0.25: ['glut_med1', 'glut_med2', 'glut_med3', 'glut_min1',
               'glut_min2', 'glut_min3', 'add_long', 'add_brev', 'add_mag1',
               'add_mag2', 'add_mag3', 'pect', 'glut_max1', 'glut_max2',
               'glut_max3', 'iliacus', 'psoas', 'quad_fem', 'gem', 'peri'],
        0.5:  ['semimem', 'semiten', 'bifemlh', 'bifemsh', 'sar', 'tfl',
               'grac', 'rect_fem', 'vas_med', 'vas_int', 'vas_lat'],
        0.75: ['med_gas', 'lat_gas', 'soleus', 'tib_post', 'tib_ant',
               'per_brev', 'per_long', 'per_tert'],
        1.0:  ['flex_dig', 'flex_hal', 'ext_dig', 'ext_hal']}
    levelOf = {m: lv for lv, ms in muscleLevel.items() for m in ms}
    muscleDistality = np.array([levelOf[m[:-2]] for m in bothSidesMuscles])
    activationWeights = np.exp(activationGradient * muscleDistality)
    activationWeights = activationWeights / np.mean(activationWeights)
    activationWeights = activationWeights.reshape(-1, 1)
    activationWeightsDM = ca.DM(activationWeights)
    print('activationGradient = {}: weight trunk {:.3f}, hip {:.3f}, '
          'knee {:.3f}, ankle {:.3f}, toes {:.3f}'.format(
              activationGradient, *[activationWeights[
                  list(muscleDistality).index(lv), 0]
                  for lv in sorted(muscleLevel)]))
    
    # Muscle-tendon parameters.
    from muscleData import getMTParameters
    # Support loading/saving muscle-tendon parameters such that OpenSim does
    # not need to be loaded. In case no muscle-tendon parameters are saved,
    # they will be loaded from the model using OpenSim's Python API.
    loadMTParameters = False
    if os.path.exists(os.path.join(
            pathModelFolder, 'mtParameters_{}.npy'.format(modelName))):
        loadMTParameters = True        
    mtParameters = getMTParameters(
        pathModel, bothSidesMuscles, loadMTParameters, modelName,
        pathModelFolder)
    if muscleStrengthScale:
        mtParameters = np.array(mtParameters, dtype=float, copy=True)
        nScaled = 0
        for prefix, factor in muscleStrengthScale.items():
            for i, m in enumerate(bothSidesMuscles):
                if m[:-2] == prefix or m[:-2].startswith(prefix):
                    mtParameters[0, i] *= factor
                    nScaled += 1
        print('muscleStrengthScale {}: {} muscles scaled'.format(
            muscleStrengthScale, nScaled))
    
    # Tendon stiffness.
    from muscleData import tendonStiffness
    # Same stiffness for all tendons by default.
    tendonStiffness = tendonStiffness(nMuscles)
    # Adjust Achilles tendon stiffness (triceps surae).
    if adjustAchillesTendonStiffness:
        AchillesTendonStiffness = settings[case]['AchillesTendonStiffness']
        musclesAchillesTendon = ['med_gas_r', 'lat_gas_r', 'soleus_r',
                                 'med_gas_l', 'lat_gas_l', 'soleus_l']
        idxMusclesAchillesTendon = [
            bothSidesMuscles.index(muscleAchillesTendon) 
            for muscleAchillesTendon in musclesAchillesTendon]
        tendonStiffness[0, idxMusclesAchillesTendon] = (
            AchillesTendonStiffness)
    
    # Muscle specific tension.
    from muscleData import specificTension
    specificTension = specificTension(bothSidesMuscles)
    
    # Hill-equilibrium. We use as muscle model the DeGrooteFregly2016 model
    # introduced in: https://pubmed.ncbi.nlm.nih.gov/27001399/.
    # In particular, we use the third formulation introduced in the paper,
    # with "normalized tendon force as a state and the scaled time derivative
    # of the normalized tendon force as a new control simplifying the
    # contraction dynamic equations".
    from casadiFunctions import hillEquilibrium
    f_hillEquilibrium = hillEquilibrium(mtParameters, tendonStiffness, 
                                        specificTension)
    
    # Activation dynamics time constants.
    activationTimeConstant = 0.015
    deactivationTimeConstant = 0.06
    
    # Indices periodic muscles.
    idxPerMuscles = (list(range(nSideMuscles, nMuscles)) + 
                     list(range(0, nSideMuscles)))
    
    # %% Joints.
    # This section is very specific to the OpenSim model being used.
    # The list 'joints' includes all coordinates of the model.
    joints = ['pelvis_tilt', 'pelvis_list', 'pelvis_rotation',
              'pelvis_tx', 'pelvis_ty', 'pelvis_tz', 
              'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
              'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
              'knee_angle_l', 'knee_angle_r', 
              'ankle_angle_l', 'ankle_angle_r', 
              'subtalar_angle_l', 'subtalar_angle_r', 
              'mtp_angle_l', 'mtp_angle_r', 
              'lumbar_extension', 'lumbar_bending', 'lumbar_rotation', 
              'arm_flex_l', 'arm_add_l', 'arm_rot_l',
              'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
              'elbow_flex_l', 'elbow_flex_r']
    # Mtp joints.
    mtpJoints = ['mtp_angle_l', 'mtp_angle_r']
    nMtpJoints = len(mtpJoints)
    
    if not withMTP:
        for joint in mtpJoints:
            joints.remove(joint)
    nJoints = len(joints)
    
    # Rotational joints.
    rotationalJoints = copy.deepcopy(joints)
    rotationalJoints.remove('pelvis_tx')
    rotationalJoints.remove('pelvis_ty')
    rotationalJoints.remove('pelvis_tz')
    from utilities import getJointIndices
    idxRotJoints = getJointIndices(joints, rotationalJoints)
    
    # Helper lists for periodic constraints.
    # The joint positions in periodicQsJointsA after half a gait cycle should
    # match the positions in periodicQsJointsB at the first time instant.
    # The order matters, eg 'hip_flexion_l' should match 'hip_flexion_r'.
    periodicQsJointsA = [
        'pelvis_tilt', 'pelvis_ty', 
        'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
        'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
        'knee_angle_l', 'knee_angle_r', 
        'ankle_angle_l', 'ankle_angle_r', 
        'subtalar_angle_l', 'subtalar_angle_r', 
        'mtp_angle_l', 'mtp_angle_r',
        'lumbar_extension', 
        'arm_flex_l', 'arm_add_l', 'arm_rot_l', 
        'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
        'elbow_flex_l', 'elbow_flex_r']
    if not withMTP:
        for joint in mtpJoints:
            periodicQsJointsA.remove(joint)
    idxPerQsJointsA = getJointIndices(joints, periodicQsJointsA)
    periodicQsJointsB = [
        'pelvis_tilt', 'pelvis_ty', 
        'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
        'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
        'knee_angle_r', 'knee_angle_l', 
        'ankle_angle_r', 'ankle_angle_l', 
        'subtalar_angle_r', 'subtalar_angle_l', 
        'mtp_angle_r', 'mtp_angle_l',
        'lumbar_extension', 
        'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
        'arm_flex_l', 'arm_add_l', 'arm_rot_l', 
        'elbow_flex_r', 'elbow_flex_l']
    if not withMTP:
        for joint in mtpJoints:
            periodicQsJointsB.remove(joint)
    idxPerQsJointsB = getJointIndices(joints, periodicQsJointsB)
    # The joint positions in periodicQsJointsC after a full gait cycle should
    # match the positions in periodicQsJointsC at the first time instant. We
    # inlcude all coordinates but pelvis_tx for a fully periodic motion.
    periodicQsJointsC = ['pelvis_tilt', 'pelvis_list', 'pelvis_rotation',
              'pelvis_ty', 'pelvis_tz', 
              'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
              'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
              'knee_angle_l', 'knee_angle_r', 
              'ankle_angle_l', 'ankle_angle_r', 
              'subtalar_angle_l', 'subtalar_angle_r', 
              'mtp_angle_l', 'mtp_angle_r', 
              'lumbar_extension', 'lumbar_bending', 'lumbar_rotation', 
              'arm_flex_l', 'arm_add_l', 'arm_rot_l',
              'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
              'elbow_flex_l', 'elbow_flex_r']
    if not withMTP:
        for joint in mtpJoints:
            periodicQsJointsB.remove(joint)
    idxPerQsJointsC = getJointIndices(joints, periodicQsJointsC)
    
    # The joint velocities in periodicQdsJointsA after half a gait cycle
    # should match the velocities in periodicQdsJointsB at the first time
    # instant.
    # The order matters, eg 'hip_flexion_l' should match 'hip_flexion_r'.
    periodicQdsJointsA = [
        'pelvis_tilt', 'pelvis_tx', 'pelvis_ty', 
        'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
        'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
        'knee_angle_l', 'knee_angle_r', 
        'ankle_angle_l', 'ankle_angle_r', 
        'subtalar_angle_l', 'subtalar_angle_r', 
        'mtp_angle_l', 'mtp_angle_r',
        'lumbar_extension', 
        'arm_flex_l', 'arm_add_l', 'arm_rot_l', 
        'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
        'elbow_flex_l', 'elbow_flex_r']
    if not withMTP:
        for joint in mtpJoints:
            periodicQdsJointsA.remove(joint)
    idxPerQdsJointsA = getJointIndices(joints, periodicQdsJointsA)
    periodicQdsJointsB = [
        'pelvis_tilt', 'pelvis_tx', 'pelvis_ty', 
        'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 
        'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 
        'knee_angle_r', 'knee_angle_l', 
        'ankle_angle_r', 'ankle_angle_l', 
        'subtalar_angle_r', 'subtalar_angle_l', 
        'mtp_angle_r', 'mtp_angle_l',
        'lumbar_extension', 
        'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
        'arm_flex_l', 'arm_add_l', 'arm_rot_l', 
        'elbow_flex_r', 'elbow_flex_l']
    if not withMTP:
        for joint in mtpJoints:
            periodicQdsJointsB.remove(joint)
    idxPerQdsJointsB = getJointIndices(joints, periodicQdsJointsB)
    
    # The joint positions and velocities in periodicOppositeJoints after half
    # a gait cycle should be opposite to those at the first time instant.
    periodicOppositeJoints = ['pelvis_list', 'pelvis_rotation', 'pelvis_tz', 
                              'lumbar_bending', 'lumbar_rotation']
    idxPerOppJoints = getJointIndices(joints, periodicOppositeJoints)
    
    # Arm joints.
    armJoints = ['arm_flex_l', 'arm_add_l', 'arm_rot_l', 
                 'arm_flex_r', 'arm_add_r', 'arm_rot_r', 
                 'elbow_flex_l', 'elbow_flex_r']
    nArmJoints = len(armJoints)
    idxArmJoints = getJointIndices(joints, armJoints)
    # The activations in periodicArmJoints after half a gait cycle should
    # match the activation in armJoints at the first time instant.
    periodicArmJoints = ['arm_flex_r', 'arm_add_r', 'arm_rot_r', 
                         'arm_flex_l', 'arm_add_l', 'arm_rot_l', 
                         'elbow_flex_r', 'elbow_flex_l']
    idxPerArmJoints = getJointIndices(armJoints, periodicArmJoints)
    
    # All but arm joints.
    noArmJoints = copy.deepcopy(joints)
    for joint in armJoints:
        noArmJoints.remove(joint)
    nNoArmJoints = len(noArmJoints)
    idxNoArmJoints = getJointIndices(joints, noArmJoints)
    
    # Ground pelvis joints.
    groundPelvisJoints = ['pelvis_tilt', 'pelvis_list', 'pelvis_rotation',
                          'pelvis_tx', 'pelvis_ty', 'pelvis_tz']
    
    # Joints with passive torques.
    # We here hard code the list to replicate previous results. 
    passiveTorqueJoints = [
        'hip_flexion_r', 'hip_flexion_l', 'hip_adduction_r', 
        'hip_adduction_l', 'hip_rotation_r', 'hip_rotation_l',              
        'knee_angle_r', 'knee_angle_l', 
        'ankle_angle_r', 'ankle_angle_l', 
        'subtalar_angle_r', 'subtalar_angle_l',
        'lumbar_extension', 'lumbar_bending', 'lumbar_rotation',
        'mtp_angle_l', 'mtp_angle_r']
    if not withMTP:
        for joint in mtpJoints:
            passiveTorqueJoints.remove(joint)
    nPassiveTorqueJoints = len(passiveTorqueJoints)
   
    # Trunk joints.
    trunkJoints = ['lumbar_extension', 'lumbar_bending', 'lumbar_rotation']
    
    # Muscle-driven joints.
    # We here hard code the list to replicate previous results. The order of
    # the coordinates is slightly different as compared to the list joints, 
    # which results in different constraints order and different trajectories.    
    muscleDrivenJoints = [
        'hip_flexion_l', 'hip_flexion_r', 'hip_adduction_l', 
        'hip_adduction_r', 'hip_rotation_l', 'hip_rotation_r',              
        'knee_angle_l', 'knee_angle_r', 
        'ankle_angle_l', 'ankle_angle_r', 
        'subtalar_angle_l', 'subtalar_angle_r',
        'lumbar_extension', 'lumbar_bending', 'lumbar_rotation']
    
    # %% Polynomial approximations.
    # Muscle-tendon lengths, velocities, and moment arms are estimated based
    # on polynomial approximations of joint positions and velocities. The
    # polynomial coefficients are fitted based on data from OpenSim and saved
    # for the current model. See more info in the instructions about how to
    # estimate the polynomial coefficients with a different model.
    from casadiFunctions import polynomialApproximation
    leftPolynomialJoints = [
        'hip_flexion_l', 'hip_adduction_l', 'hip_rotation_l', 'knee_angle_l',
        'ankle_angle_l', 'subtalar_angle_l', 'mtp_angle_l'] 
    rightPolynomialJoints = [
        'hip_flexion_r', 'hip_adduction_r', 'hip_rotation_r', 'knee_angle_r',
        'ankle_angle_r', 'subtalar_angle_r', 'mtp_angle_r']
    trunkPolynomialJoints = [
        'lumbar_extension', 'lumbar_bending', 'lumbar_rotation']
    if not withMTP:
        leftPolynomialJoints.remove(mtpJoints[0])
        rightPolynomialJoints.remove(mtpJoints[1])
    # nPolynomialJoints = len(leftPolynomialJoints)
    
    loadPolynomialData = False
    # Support loading/saving polynomial data such that they do not needed to
    # be recomputed every time.
    if (os.path.exists(
            os.path.join(pathModelFolder, 
                         '{}_polynomial_{}.npy'.format(modelName, 'r'))) and
        os.path.exists(
            os.path.join(pathModelFolder, 
                         '{}_polynomial_{}.npy'.format(modelName, 'l')))):
        loadPolynomialData = True
    from muscleData import getPolynomialData
    polynomialData = {}
    
    polynomialData['r'] = getPolynomialData(
        loadPolynomialData, pathModelFolder, modelName, 
        pathMotionFile4Polynomials, rightPolynomialJoints, 
        rightSideMuscles[:-3], side='r')
    polynomialData['l'] = getPolynomialData(
        loadPolynomialData, pathModelFolder, modelName, 
        pathMotionFile4Polynomials, leftPolynomialJoints, 
        leftSideMuscles[:-3], side='l')
    polynomialData['trunk'] = getPolynomialData(
        loadPolynomialData, pathModelFolder, modelName, 
        pathMotionFile4Polynomials, trunkPolynomialJoints, trunkMuscles,
        side='trunk')
    if loadPolynomialData:
        polynomialData['r'] = polynomialData['r'].item()
        polynomialData['l'] = polynomialData['l'].item()
        polynomialData['trunk'] = polynomialData['trunk'].item()
    # Optional muscle-geometry variant (e.g. abductor lever arm): leg
    # polynomials loaded from tagged files, everything else unchanged.
    polynomialTag = ''
    if 'polynomialTag' in settings[case]:
        polynomialTag = settings[case]['polynomialTag']
    if polynomialTag:
        assert loadPolynomialData, 'polynomialTag requires baseline polynomial files'
        for side in ['r', 'l']:
            pathTag = os.path.join(pathModelFolder, '{}_{}_polynomial_{}.json'.format(
                modelName, polynomialTag, side))
            assert os.path.exists(pathTag), pathTag
            import json
            with open(pathTag) as fTag:
                polynomialTagData = json.load(fTag)
            for m in polynomialTagData:
                polynomialTagData[m]['coefficients'] = np.array(
                    polynomialTagData[m]['coefficients'])
                polynomialTagData[m]['spanning'] = np.array(
                    polynomialTagData[m]['spanning'], dtype=np.int32)
            for m in polynomialData[side]:
                assert (list(polynomialTagData[m]['spanning']) ==
                        list(polynomialData[side][m]['spanning'])), m
            polynomialData[side] = polynomialTagData
        print('polynomialTag {}: glut_med1_r coefficient[0] = {:.6f}'.format(
            polynomialTag, polynomialData['r']['glut_med1_r']['coefficients'][0]))
    
    # The function f_polynomial takes as inputs joint positions and velocities
    # from one side (trunk included), and returns muscle-tendon lengths,
    # velocities, and moments for the muscle of that side (trunk included).
    f_polynomial = {}
    f_polynomial['r'] = polynomialApproximation(
        rightSideMuscles[:-3], polynomialData['r'], len(rightPolynomialJoints))
    f_polynomial['l'] = polynomialApproximation(
        leftSideMuscles[:-3], polynomialData['l'], len(rightPolynomialJoints))
    f_polynomial['trunk'] = polynomialApproximation(
        trunkMuscles, polynomialData['trunk'], len(trunkPolynomialJoints))
    leftPolJointIdx = getJointIndices(joints, leftPolynomialJoints)
    rightPolJointIdx = getJointIndices(joints, rightPolynomialJoints)
    trunkPolJointIdx = getJointIndices(joints, trunkPolynomialJoints)
    
    # Helper indices.  
    sidePolMuscleIdx = [muscles.index(i) for i in rightSideMuscles[:-3]]
    leftTrunkPolMuscleIdx = [trunkMuscles.index(i) for i in leftTrunkMuscles]
    rightTrunkPolMuscleIdx = [trunkMuscles.index(i) for i in rightTrunkMuscles]   
    from utilities import getMomentArmIndices
    momentArmIndices = getMomentArmIndices(
        rightSideMuscles, leftPolynomialJoints, rightPolynomialJoints,
        polynomialData['r'])
    for joint in trunkPolynomialJoints:
        momentArmIndices[joint] = getJointIndices(bothSidesMuscles, 
                                                  trunkMuscles)
    
    trunkMomentArmPolynomialIndices = (
        [muscles.index(i) for i in leftTrunkMuscles] + 
        [muscles.index(i) for i in rightTrunkMuscles])
    
    # Plot polynomial approximations (when possible) for sanity check.
    plotPolynomials = False
    if plotPolynomials:
        from polynomials import testPolynomials        
        path_data4PolynomialFitting = os.path.join(
            pathModelFolder, 'data4PolynomialFitting_{}.npy'.format(modelName))
        data4PolynomialFitting = np.load(path_data4PolynomialFitting, 
                                         allow_pickle=True).item()
        _ = testPolynomials(data4PolynomialFitting, rightPolynomialJoints, 
                            rightSideMuscles[:-3], f_polynomial['r'], 
                            polynomialData['r'], momentArmIndices)
        _ = testPolynomials(data4PolynomialFitting, leftPolynomialJoints, 
                            leftSideMuscles[:-3], f_polynomial['l'], 
                            polynomialData['l'], momentArmIndices)
        
    # %% External function.
    # The external function is written in C++ and compiled as a library, which
    # can then be called with CasADi. In the external function, we build the
    # OpenSim model and run inverse dynamics. The function takes as inputs
    # joint positions, velocities, and accelerations, which are states and
    # controls of the optimal control problem. The external function returns
    # joint torques as well as some outputs of interest, eg segment origins,
    # that you may want to use as part of the problem formulation.
    if platform.system() == 'Windows':
        ext_F = '.dll'
    elif platform.system() == 'Darwin':
        ext_F = '.dylib'
    elif platform.system() == 'Linux':
        ext_F = '.so'
    else:
        raise ValueError("Platform not supported.")
    
    F = ca.external('F', os.path.join(pathModelFolder, modelName + ext_F))        
    F_map = np.load(os.path.join(pathModelFolder, modelName + '_map.npy'), 
        allow_pickle=True).item()  
    
    # The external function F outputs joint torques, ground reaction forces,
    # ground reaction moments, and 3D positions of body origins. The order is
    # given in the F_map dict.
    # Origins calcaneus (2D).
    idxCalcOr_r = [F_map['body_origins']['calcn_r'][0],
                   F_map['body_origins']['calcn_r'][2]]
    idxCalcOr_l = [F_map['body_origins']['calcn_l'][0],
                   F_map['body_origins']['calcn_l'][2]]
    # Origins femurs (2D).
    idxFemurOr_r = [F_map['body_origins']['femur_r'][0],
                    F_map['body_origins']['femur_r'][2]]
    idxFemurOr_l = [F_map['body_origins']['femur_l'][0],
                    F_map['body_origins']['femur_l'][2]]
    # Origins hands (2D).
    idxHandOr_r = [F_map['body_origins']['hand_r'][0],
                   F_map['body_origins']['hand_r'][2]]
    idxHandOr_l = [F_map['body_origins']['hand_l'][0],
                   F_map['body_origins']['hand_l'][2]]
    # Origins tibias (2D).
    idxTibiaOr_r = [F_map['body_origins']['tibia_r'][0],
                    F_map['body_origins']['tibia_r'][2]]
    idxTibiaOr_l = [F_map['body_origins']['tibia_l'][0],
                    F_map['body_origins']['tibia_l'][2]]
    # Origins toes (2D).
    idxToesOr_r = [F_map['body_origins']['toes_r'][0],
                   F_map['body_origins']['toes_r'][2]]
    idxToesOr_l = [F_map['body_origins']['toes_l'][0],
                   F_map['body_origins']['toes_l'][2]]
    # Ground reaction forces (GRFs).
    idxGRF_r = list(F_map['GRFs']['right'])
    idxGRF_l = list(F_map['GRFs']['left'])
    idxGRF = idxGRF_r + idxGRF_l
    NGRF = len(idxGRF)
    # Origins calcaneus (3D).
    idxCalcOr3D_r = list(F_map['body_origins']['calcn_r'])
    idxCalcOr3D_l = list(F_map['body_origins']['calcn_l'])
    idxCalcOr3D = idxCalcOr3D_r + idxCalcOr3D_l
    NCalcOr3D = len(idxCalcOr3D)
    # Ground reaction moments (GRMs).
    idxGRM_r = list(F_map['GRMs']['right'])
    idxGRM_l = list(F_map['GRMs']['left'])
    idxGRM = idxGRM_r + idxGRM_l
    NGRM = len(idxGRM)

    # Vertical-axis (y) components of GRMs.
    idxGRMz_r = idxGRM_r[1]
    idxGRMz_l = idxGRM_l[1]
    idxPelRot = joints.index('pelvis_rotation')
    idxHipFlex_r = joints.index('hip_flexion_r')
    idxHipFlex_l = joints.index('hip_flexion_l')
    idxLumRot = joints.index('lumbar_rotation')
    pelvisTrack_a, pelvisTrack_b = 0.0, 0.0
    if weights['pelvisTrackTerm'] != 0:
        expKin = np.load(os.path.join(pathOpenSimModel, 'Hamner_modified',
                                      'experimentalData.npy'),
                         allow_pickle=True).item()['Hamner_modified'][
                             'kinematics']['positions']['mean']
        expPel = expKin['pelvis_rotation'].to_numpy(dtype=float)
        expDHF = (expKin['hip_flexion_r'] -
                  expKin['hip_flexion_l']).to_numpy(dtype=float)
        ratioH1 = (np.fft.rfft(expPel - expPel.mean())[1] /
                   np.fft.rfft(expDHF - expDHF.mean())[1])
        pelvisTrack_a, pelvisTrack_b = ratioH1.real, ratioH1.imag
    print('pelvisTrackTerm = {}: a = {:.4f}, b = {:.4f} | '
          'lumbarRotStiffness = {} N m/rad | lumbarTorqueTerm = {} | '
          'hipRotStiffness = {} N m/rad | subtalarStiffness = {} N m/rad | '
          'freeMomentTerm = {} | hipRotSlack = {} deg | '
          'torsoYawAccTerm = {}'.format(
              weights['pelvisTrackTerm'], pelvisTrack_a, pelvisTrack_b,
              lumbarRotStiffness, weights['lumbarTorqueTerm'],
              hipRotStiffness, subtalarStiffness, weights['freeMomentTerm'],
              hipRotSlack, weights['torsoYawAccTerm']))
    idxPelTx = joints.index('pelvis_tx')
    idxPelTz = joints.index('pelvis_tz')
    
    # Helper lists to map order of joints defined here and in F.
    idxGroundPelvisJointsinF = [F_map['residuals'][joint] 
                                for joint in groundPelvisJoints]    
    idxJoints4F = [joints.index(joint) 
                   for joint in list(F_map['residuals'].keys())]
    
    # %% Metabolic energy model. 
    maximalIsometricForce = mtParameters[0, :]
    optimalFiberLength = mtParameters[1, :]
    muscleVolume = np.multiply(maximalIsometricForce, optimalFiberLength)
    muscleMass = np.divide(np.multiply(muscleVolume, 1059.7), 
                           np.multiply(specificTension[0, :].T, 1e6))
    from muscleData import slowTwitchRatio
    slowTwitchRatios = slowTwitchRatio(bothSidesMuscles).flatten()
    smoothingConstant = 10
    from casadiFunctions import metabolicsBhargava
    f_metabolicsBhargava = metabolicsBhargava(
        slowTwitchRatios, maximalIsometricForce, muscleMass, smoothingConstant)
    
    # %% Arm activation dynamics.
    from casadiFunctions import armActivationDynamics
    f_armActivationDynamics = armActivationDynamics(nArmJoints)
    
    # %% Passive joint torques.
    from casadiFunctions import getLimitTorques
    from muscleData import passiveTorqueData
    damping = 0.1
    f_passiveTorque = {}
    for joint in passiveTorqueJoints:
        f_passiveTorque[joint] = getLimitTorques(
            passiveTorqueData(joint)[0],
            passiveTorqueData(joint)[1], damping)
    
    from casadiFunctions import getLinearPassiveTorques
    stiffnessArm = 0
    dampingArm = 0.1
    f_linearPassiveArmTorque = getLinearPassiveTorques(stiffnessArm, 
                                                       dampingArm)
    stiffnessMtp = 25
    f_linearPassiveMtpTorque = getLinearPassiveTorques(stiffnessMtp, 
                                                       dampingMtp)
    
    # %% Other helper CasADi functions.
    from casadiFunctions import normSumPow
    from casadiFunctions import diffTorques
    f_NMusclesSum2 = normSumPow(nMuscles, 2)
    f_nArmJointsSum2 = normSumPow(nArmJoints, 2)
    f_nNoArmJointsSum2 = normSumPow(nNoArmJoints, 2)
    f_nPassiveTorqueJointsSum2 = normSumPow(nPassiveTorqueJoints, 2)
    f_diffTorques = diffTorques()
    
    # %% Bounds of the optimal control problem.
    # Load average walking motion used for setting up some of the bounds and 
    # initial guess.
    if gaitCycleSimulation == 'half':
        nametrial_walk_IK = 'IK_InitialGuess_halfGaitCycle.mot'
    elif gaitCycleSimulation == 'full':
        nametrial_walk_IK = 'IK_InitialGuess_fullGaitCycle.mot'        
    pathIK_walk = os.path.join(pathOpenSimModel, 'templates', 
                               'InverseKinematics', nametrial_walk_IK)
    from utilities import getIK
    Qs_walk_filt = getIK(pathIK_walk, joints)[1]
    
    from bounds import bounds
    bounds = bounds(Qs_walk_filt, joints, rightSideMuscles, armJoints, 
                    targetSpeed)
    
    # Static parameters.
    ubFinalTime, lbFinalTime = bounds.getBoundsFinalTime(gaitCycleSimulation)
    
    # States.
    ubA, lbA, scalingA = bounds.getBoundsActivation()
    ubAk = ca.vec(ubA.to_numpy().T * np.ones((1, N+1))).full()
    lbAk = ca.vec(lbA.to_numpy().T * np.ones((1, N+1))).full()
    ubAj = ca.vec(ubA.to_numpy().T * np.ones((1, d*N))).full()
    lbAj = ca.vec(lbA.to_numpy().T * np.ones((1, d*N))).full()
    
    ubF, lbF, scalingF = bounds.getBoundsForce()
    ubFk = ca.vec(ubF.to_numpy().T * np.ones((1, N+1))).full()
    lbFk = ca.vec(lbF.to_numpy().T * np.ones((1, N+1))).full()
    ubFj = ca.vec(ubF.to_numpy().T * np.ones((1, d*N))).full()
    lbFj = ca.vec(lbF.to_numpy().T * np.ones((1, d*N))).full()
        
    ubQs, lbQs, scalingQs, ubQs0, lbQs0 = bounds.getBoundsPosition()
    ubQsk = ca.vec(ubQs.to_numpy().T * np.ones((1, N+1))).full()
    lbQsk = ca.vec(lbQs.to_numpy().T * np.ones((1, N+1))).full()
    ubQsj = ca.vec(ubQs.to_numpy().T * np.ones((1, d*N))).full()
    lbQsj = ca.vec(lbQs.to_numpy().T * np.ones((1, d*N))).full()
    # We want to further constraint the pelvis_tx position at the first mesh
    # point, such that the model starts walking with pelvis_tx=0.
    lbQsk[joints.index('pelvis_tx')] = lbQs0['pelvis_tx'].to_numpy()
    ubQsk[joints.index('pelvis_tx')] = ubQs0['pelvis_tx'].to_numpy()
    
    ubQds, lbQds, scalingQds = bounds.getBoundsVelocity()
    ubQdsk = ca.vec(ubQds.to_numpy().T * np.ones((1, N+1))).full()
    lbQdsk = ca.vec(lbQds.to_numpy().T * np.ones((1, N+1))).full()
    ubQdsj = ca.vec(ubQds.to_numpy().T * np.ones((1, d*N))).full()
    lbQdsj = ca.vec(lbQds.to_numpy().T * np.ones((1, d*N))).full()
    
    ubArmA, lbArmA, scalingArmA = bounds.getBoundsArmActivation()
    ubArmAk = ca.vec(ubArmA.to_numpy().T * np.ones((1, N+1))).full()
    lbArmAk = ca.vec(lbArmA.to_numpy().T * np.ones((1, N+1))).full()
    ubArmAj = ca.vec(ubArmA.to_numpy().T * np.ones((1, d*N))).full()
    lbArmAj = ca.vec(lbArmA.to_numpy().T * np.ones((1, d*N))).full()
    
    # Controls.
    ubADt, lbADt, scalingADt = bounds.getBoundsActivationDerivative()
    ubADtk = ca.vec(ubADt.to_numpy().T * np.ones((1, N))).full()
    lbADtk = ca.vec(lbADt.to_numpy().T * np.ones((1, N))).full()
    
    ubArmE, lbArmE, scalingArmE = bounds.getBoundsArmExcitation()
    ubArmEk = ca.vec(ubArmE.to_numpy().T * np.ones((1, N))).full()
    lbArmEk = ca.vec(lbArmE.to_numpy().T * np.ones((1, N))).full()
    
    # Slack controls.
    ubQdds, lbQdds, scalingQdds = bounds.getBoundsAcceleration()
    ubQddsj = ca.vec(ubQdds.to_numpy().T * np.ones((1, d*N))).full()
    lbQddsj = ca.vec(lbQdds.to_numpy().T * np.ones((1, d*N))).full()
    
    ubFDt, lbFDt, scalingFDt = bounds.getBoundsForceDerivative()
    ubFDtj = ca.vec(ubFDt.to_numpy().T * np.ones((1, d*N))).full()
    lbFDtj = ca.vec(lbFDt.to_numpy().T * np.ones((1, d*N))).full()
    
    # Other.
    _, _, scalingMtpE = bounds.getBoundsMtpExcitation()
    
    # %% Initial guess of the optimal control problem.
    if guessType == 'coldStart':
        from guesses import coldStart
        guess = coldStart(N, d, joints, bothSidesMuscles, targetSpeed)
    elif guessType == 'hotStart':
        from guesses import hotStart
        guess = hotStart(Qs_walk_filt, N, d, joints, bothSidesMuscles,
                         targetSpeed, periodicQsJointsA, 
                         periodicQdsJointsA, periodicOppositeJoints)

    # Static parameters.
    gFinalTime = guess.getGuessFinalTime(gaitCycleSimulation)
    
    # States.
    gA = guess.getGuessActivation(scalingA)
    gACol = guess.getGuessActivationCol()
    gF = guess.getGuessForce(scalingF)
    gFCol = guess.getGuessForceCol()
    gQs = guess.getGuessPosition(scalingQs)
    gQsCol = guess.getGuessPositionCol()
    gQds = guess.getGuessVelocity(scalingQds)
    gQdsCol = guess.getGuessVelocityCol()    
    gArmA = guess.getGuessTorqueActuatorActivation(armJoints)
    gArmACol = guess.getGuessTorqueActuatorActivationCol(armJoints)
    
    # Controls.
    gADt = guess.getGuessActivationDerivative(scalingADt)
    gArmE = guess.getGuessTorqueActuatorExcitation(armJoints)
    
    # Slack controls.
    gQdds = guess.getGuessAcceleration(scalingQdds)
    gQddsCol = guess.getGuessAccelerationCol()
    gFDt = guess.getGuessForceDerivative(scalingFDt)
    gFDtCol = guess.getGuessForceDerivativeCol()

    # Optional joint locking (11-17, 'chimpanzee-like upper body' test):
    # the listed coordinates are confined to +/- lockTolDeg around the mean of
    # the initial guess (IK posture) at all mesh and collocation points, e.g.
    # arms held (arm_*, elbow_*) or a rigid waist (lumbar_rotation).
    lockJoints = []
    if 'lockJoints' in settings[case]:
        lockJoints = settings[case]['lockJoints']
    lockTolDeg = 1.0
    if 'lockTolDeg' in settings[case]:
        lockTolDeg = settings[case]['lockTolDeg']
    lockCenter = {}
    for jl in lockJoints:     # centres from the unmodified guess first
        sc = float(scalingQs.iloc[0][jl])
        if jl in periodicOppositeJoints:
            # antisymmetric over the half cycle (q_end = -q_start): lock at 0
            lockCenter[jl] = 0.0
        elif (jl[-2:] in ('_r', '_l') and
              jl[:-2] + {'_r': '_l', '_l': '_r'}[jl[-2:]] in joints):
            # left/right swap over the half cycle: bilateral mean (rad)
            jo = jl[:-2] + {'_r': '_l', '_l': '_r'}[jl[-2:]]
            lockCenter[jl] = 0.5 * (
                np.mean(gQs[jl].to_numpy()) * sc +
                np.mean(gQs[jo].to_numpy()) * float(scalingQs.iloc[0][jo]))
        else:
            lockCenter[jl] = np.mean(gQs[jl].to_numpy()) * sc
    for jl in lockJoints:
        ij = joints.index(jl)
        sc = float(scalingQs.iloc[0][jl])
        center = lockCenter[jl] / sc
        tol = np.deg2rad(lockTolDeg) / sc
        lbQsk[ij::nJoints] = center - tol
        ubQsk[ij::nJoints] = center + tol
        lbQsj[ij::nJoints] = center - tol
        ubQsj[ij::nJoints] = center + tol
        gQs[jl] = center
        gQsCol[jl] = center
        gQds[jl] = 0
        gQdsCol[jl] = 0
        print('lockJoints: {} fixed at {:.2f} deg (+/- {} deg)'.format(
            jl, np.rad2deg(center * sc), lockTolDeg))
    
    # %% Optimal control problem.
    if solveProblem: 
        #######################################################################
        # Initialize opti instance.
        # Opti is a collection of CasADi helper classes:
        # https://web.casadi.org/docs/#opti-stack
        opti = ca.Opti()
        
        #######################################################################
        # Static parameters.
        # Final time.
        finalTime = opti.variable()
        if fixedStrideTime is not None:
            # 11-09: a hard equality (finalTime == T/2) became lb == ub in
            # solve_with_bounds, i.e. an IPOPT fixed variable; cases 181/210
            # then spent 25-40 s per iteration inside IPOPT (vs 0.7 s).
            # Use a single narrow band (+/-0.1%, ~0.5 ms) instead.
            assert gaitCycleSimulation == 'half'
            tFix = fixedStrideTime / 2
            opti.subject_to(opti.bounded(tFix * (1 - 1e-3), finalTime,
                                         tFix * (1 + 1e-3)))
            opti.set_initial(finalTime, tFix)
            print('fixedStrideTime = {} s (final time {} s, band +/-0.1%)'.format(
                fixedStrideTime, tFix))
        else:
            opti.subject_to(opti.bounded(lbFinalTime.iloc[0]['time'],
                                         finalTime,
                                         ubFinalTime.iloc[0]['time']))
            opti.set_initial(finalTime, gFinalTime)
        assert lbFinalTime.iloc[0]['time'] <= gFinalTime, (
            "Error lower bound final time")
        assert ubFinalTime.iloc[0]['time'] >= gFinalTime, (
            "Error upper bound final time")
        
        #######################################################################
        # States.
        # Muscle activation at mesh points.
        a = opti.variable(nMuscles, N+1)
        opti.subject_to(opti.bounded(lbAk, ca.vec(a), ubAk))
        opti.set_initial(a, gA.to_numpy().T)
        assert np.alltrue(lbAk <= ca.vec(gA.to_numpy().T).full()), (
            "Error lower bound muscle activation")
        assert np.alltrue(ubAk >= ca.vec(gA.to_numpy().T).full()), (
            "Error upper bound muscle activation")
        # Muscle activation at collocation points.
        a_col = opti.variable(nMuscles, d*N)
        opti.subject_to(opti.bounded(lbAj, ca.vec(a_col), ubAj))
        opti.set_initial(a_col, gACol.to_numpy().T)
        assert np.alltrue(lbAj <= ca.vec(gACol.to_numpy().T).full()), (
            "Error lower bound muscle activation collocation points")
        assert np.alltrue(ubAj >= ca.vec(gACol.to_numpy().T).full()), (
            "Error upper bound muscle activation collocation points")
        # Tendon force at mesh points.
        normF = opti.variable(nMuscles, N+1)
        opti.subject_to(opti.bounded(lbFk, ca.vec(normF), ubFk))
        opti.set_initial(normF, gF.to_numpy().T)
        assert np.alltrue(lbFk <= ca.vec(gF.to_numpy().T).full()), (
            "Error lower bound muscle force")
        assert np.alltrue(ubFk >= ca.vec(gF.to_numpy().T).full()), (
            "Error upper bound muscle force")
        # Tendon force at collocation points.
        normF_col = opti.variable(nMuscles, d*N)
        opti.subject_to(opti.bounded(lbFj, ca.vec(normF_col), ubFj))
        opti.set_initial(normF_col, gFCol.to_numpy().T)
        assert np.alltrue(lbFj <= ca.vec(gFCol.to_numpy().T).full()), (
            "Error lower bound muscle force collocation points")
        assert np.alltrue(ubFj >= ca.vec(gFCol.to_numpy().T).full()), (
            "Error upper bound muscle force collocation points")
        # Joint position at mesh points.
        Qs = opti.variable(nJoints, N+1)
        opti.subject_to(opti.bounded(lbQsk, ca.vec(Qs), ubQsk))
        opti.set_initial(Qs, gQs.to_numpy().T)
        if not guessType == 'coldStart':
            assert np.alltrue(lbQsk <= ca.vec(gQs.to_numpy().T).full()), (
                "Error lower bound joint position")
            assert np.alltrue(ubQsk >= ca.vec(gQs.to_numpy().T).full()), (
                "Error upper bound joint position")
        # Joint position at collocation points.
        Qs_col = opti.variable(nJoints, d*N)
        opti.subject_to(opti.bounded(lbQsj, ca.vec(Qs_col), ubQsj))
        opti.set_initial(Qs_col, gQsCol.to_numpy().T)
        if not guessType == 'coldStart':
            assert np.alltrue(lbQsj <= ca.vec(gQsCol.to_numpy().T).full()), (
                "Error lower bound joint position collocation points")
            assert np.alltrue(ubQsj >= ca.vec(gQsCol.to_numpy().T).full()), (
                "Error upper bound joint position collocation points")
        # Joint velocity at mesh points.
        Qds = opti.variable(nJoints, N+1)
        opti.subject_to(opti.bounded(lbQdsk, ca.vec(Qds), ubQdsk))
        opti.set_initial(Qds, gQds.to_numpy().T)
        assert np.alltrue(lbQdsk <= ca.vec(gQds.to_numpy().T).full()), (
            "Error lower bound joint velocity")
        assert np.alltrue(ubQdsk >= ca.vec(gQds.to_numpy().T).full()), (
            "Error upper bound joint velocity")
        # Joint velocity at collocation points.
        Qds_col = opti.variable(nJoints, d*N)
        opti.subject_to(opti.bounded(lbQdsj, ca.vec(Qds_col), ubQdsj))
        opti.set_initial(Qds_col, gQdsCol.to_numpy().T)
        assert np.alltrue(lbQdsj <= ca.vec(gQdsCol.to_numpy().T).full()), (
            "Error lower bound joint velocity collocation points")
        assert np.alltrue(ubQdsj >= ca.vec(gQdsCol.to_numpy().T).full()), (
            "Error upper bound joint velocity collocation points")
        # Arm activation at mesh points.
        aArm = opti.variable(nArmJoints, N+1)
        opti.subject_to(opti.bounded(lbArmAk, ca.vec(aArm), ubArmAk))
        opti.set_initial(aArm, gArmA.to_numpy().T)
        assert np.alltrue(lbArmAk <= ca.vec(gArmA.to_numpy().T).full()), (
            "Error lower bound arm activation")
        assert np.alltrue(ubArmAk >= ca.vec(gArmA.to_numpy().T).full()), (
            "Error upper bound arm activation")
        # Arm activation at collocation points.
        aArm_col = opti.variable(nArmJoints, d*N)
        opti.subject_to(opti.bounded(lbArmAj, ca.vec(aArm_col), ubArmAj))
        opti.set_initial(aArm_col, gArmACol.to_numpy().T)
        assert np.alltrue(lbArmAj <= ca.vec(gArmACol.to_numpy().T).full()), (
            "Error lower bound arm activation collocation points")
        assert np.alltrue(ubArmAj >= ca.vec(gArmACol.to_numpy().T).full()), (
            "Error upper bound arm activation collocation points")
        
        #######################################################################
        # Controls.
        # Muscle activation derivative at mesh points.
        aDt = opti.variable(nMuscles, N)
        opti.subject_to(opti.bounded(lbADtk, ca.vec(aDt), ubADtk))
        opti.set_initial(aDt, gADt.to_numpy().T)
        assert np.alltrue(lbADtk <= ca.vec(gADt.to_numpy().T).full()), (
            "Error lower bound muscle activation derivative")
        assert np.alltrue(ubADtk >= ca.vec(gADt.to_numpy().T).full()), (
            "Error upper bound muscle activation derivative")
        # Arm excitation at mesh points.
        eArm = opti.variable(nArmJoints, N)
        opti.subject_to(opti.bounded(lbArmEk, ca.vec(eArm), ubArmEk))
        opti.set_initial(eArm, gArmE.to_numpy().T)
        assert np.alltrue(lbArmEk <= ca.vec(gArmE.to_numpy().T).full()), (
            "Error lower bound arm excitation")
        assert np.alltrue(ubArmEk >= ca.vec(gArmE.to_numpy().T).full()), (
            "Error upper bound arm excitation")
        
        #######################################################################
        # Slack controls.
        # Tendon force derivative at collocation points.
        normFDt_col = opti.variable(nMuscles, d*N)
        opti.subject_to(opti.bounded(lbFDtj, ca.vec(normFDt_col), ubFDtj))
        opti.set_initial(normFDt_col, gFDtCol.to_numpy().T)
        assert np.alltrue(lbFDtj <= ca.vec(gFDtCol.to_numpy().T).full()), (
            "Error lower bound muscle force derivative")
        assert np.alltrue(ubFDtj >= ca.vec(gFDtCol.to_numpy().T).full()), (
            "Error upper bound muscle force derivative")
        # Joint velocity derivative (acceleration) at collocation points.
        Qdds_col = opti.variable(nJoints, d*N)
        opti.subject_to(opti.bounded(lbQddsj, ca.vec(Qdds_col),
                                     ubQddsj))
        opti.set_initial(Qdds_col, gQddsCol.to_numpy().T)
        assert np.alltrue(lbQddsj <= ca.vec(gQddsCol.to_numpy().T).full()), (
            "Error lower bound joint velocity derivative")
        assert np.alltrue(ubQddsj >= ca.vec(gQddsCol.to_numpy().T).full()), (
            "Error upper bound joint velocity derivative")

        # Optional warm start from the solution of another case (same N and
        # problem structure, so opti.x has the same ordering as w_opt.npy).
        if 'initialGuessFromCase' in settings[case]:
            pathW0 = os.path.join(
                pathTrajectories,
                'Case_' + str(settings[case]['initialGuessFromCase']),
                'w_opt.npy')
            w0 = np.load(pathW0).flatten()
            assert w0.shape[0] == opti.x.shape[0], (
                'Warm start size mismatch: {} vs {}'.format(
                    w0.shape[0], opti.x.shape[0]))
            opti.set_initial(opti.x, w0)
            print('Initial guess: solution of case {} ({} variables)'.format(
                settings[case]['initialGuessFromCase'], w0.shape[0]))
            
        ####################################################################### 
        # Parallel formulation - initialize variables.
        # Static parameters.
        tf = ca.MX.sym('tf')
        # States.
        ak = ca.MX.sym('ak', nMuscles)
        aj = ca.MX.sym('aj', nMuscles, d)    
        akj = ca.horzcat(ak, aj)    
        normFk = ca.MX.sym('normFk', nMuscles)
        normFj = ca.MX.sym('normFj', nMuscles, d)
        normFkj = ca.horzcat(normFk, normFj)       
        Qsk = ca.MX.sym('Qsk', nJoints)
        Qsj = ca.MX.sym('Qsj', nJoints, d)
        Qskj = ca.horzcat(Qsk, Qsj)    
        Qdsk = ca.MX.sym('Qdsk', nJoints)
        Qdsj = ca.MX.sym('Qdsj', nJoints, d)
        Qdskj = ca.horzcat(Qdsk, Qdsj)    
        aArmk = ca.MX.sym('aArmk', nArmJoints)
        aArmj = ca.MX.sym('aArmj', nArmJoints, d)
        aArmkj = ca.horzcat(aArmk, aArmj)
        # Controls.
        aDtk = ca.MX.sym('aDtk', nMuscles)    
        eArmk = ca.MX.sym('eArmk', nArmJoints)
        # Slack controls.
        normFDtj = ca.MX.sym('normFDtj', nMuscles, d);
        Qddsj = ca.MX.sym('Qddsj', nJoints, d)
        
        #######################################################################
        # Time step.
        h = tf / N
        
        #######################################################################
        # Collocation matrices.
        tau = ca.collocation_points(d,'radau');
        [C,D] = ca.collocation_interpolators(tau);
        # Missing matrix B, add manually.
        B = [0, 0.376403062700467, 0.512485826188421, 0.111111111111111]
        
        #######################################################################
        # Initialize cost function and constraint vectors.
        J = 0
        eq_constr = []
        ineq_constr1 = []
        ineq_constr2 = []
        ineq_constr3 = []
        ineq_constr4 = []
        ineq_constr5 = [] 
        ineq_constr6 = [] 
            
        #######################################################################
        # Loop over collocation points.
        for j in range(d):
            ###################################################################
            # Unscale variables.
            # States.
            normFkj_nsc = normFkj * (scalingF.to_numpy().T * np.ones((1, d+1)))
            Qskj_nsc = Qskj * (scalingQs.to_numpy().T * np.ones((1, d+1)))
            Qdskj_nsc = Qdskj * (scalingQds.to_numpy().T * np.ones((1, d+1)))
            # Controls.
            aDtk_nsc = aDtk * (scalingADt.to_numpy().T)
            # Slack controls.
            normFDtj_nsc = normFDtj * (
                scalingFDt.to_numpy().T * np.ones((1, d)))
            Qddsj_nsc = Qddsj * (scalingQdds.to_numpy().T * np.ones((1, d))) 
            # Qs and Qds are intertwined in the external function.
            QsQdskj_nsc = ca.MX(nJoints*2, d+1)
            QsQdskj_nsc[::2, :] = Qskj_nsc[idxJoints4F, :]
            QsQdskj_nsc[1::2, :] = Qdskj_nsc[idxJoints4F, :]
            
            ###################################################################
            # Polynomial approximations.
            # Left side.
            Qsinj_l = Qskj_nsc[leftPolJointIdx, j+1]
            Qdsinj_l = Qdskj_nsc[leftPolJointIdx, j+1]
            [lMTj_l, vMTj_l, dMj_l] = f_polynomial['l'](Qsinj_l, Qdsinj_l)
            # Right side.
            Qsinj_r = Qskj_nsc[rightPolJointIdx, j+1]
            Qdsinj_r = Qdskj_nsc[rightPolJointIdx, j+1]
            [lMTj_r, vMTj_r, dMj_r] = f_polynomial['r'](Qsinj_r, Qdsinj_r)
            # Trunk.
            Qsinj_trunk = Qskj_nsc[trunkPolJointIdx, j+1]
            Qdsinj_trunk = Qdskj_nsc[trunkPolJointIdx, j+1]
            [lMTj_trunk, vMTj_trunk, dMj_trunk] = f_polynomial['trunk'](
                Qsinj_trunk, Qdsinj_trunk)
            # Muscle-tendon lengths and velocities.
            lMTj_lr = ca.vertcat(lMTj_l[sidePolMuscleIdx],
                                 lMTj_trunk[leftTrunkPolMuscleIdx],
                                 lMTj_r[sidePolMuscleIdx],
                                 lMTj_trunk[rightTrunkPolMuscleIdx])
            vMTj_lr = ca.vertcat(vMTj_l[sidePolMuscleIdx],
                                 vMTj_trunk[leftTrunkPolMuscleIdx],
                                 vMTj_r[sidePolMuscleIdx],
                                 vMTj_trunk[rightTrunkPolMuscleIdx],)
            # Moment arms.
            dMj = {}
            # Left side.
            for c_j, joint in enumerate(leftPolynomialJoints):
                if ((joint != 'mtp_angle_l') and 
                    (joint != 'lumbar_extension') and
                    (joint != 'lumbar_bending') and 
                    (joint != 'lumbar_rotation')):
                        dMj[joint] = dMj_l[momentArmIndices[joint], c_j]
            # Right side.
            for c_j, joint in enumerate(rightPolynomialJoints):
                if ((joint != 'mtp_angle_r') and 
                    (joint != 'lumbar_extension') and
                    (joint != 'lumbar_bending') and 
                    (joint != 'lumbar_rotation')):
                        # We need to adjust momentArmIndices for the right side
                        # since the polynomial indices are 'one-sided'. We 
                        # subtract by the number of side muscles.
                        c_ma = [
                            i - nSideMuscles for i in momentArmIndices[joint]]
                        dMj[joint] = dMj_r[c_ma, c_j]
            # Trunk.
            for c_j, joint in enumerate(trunkJoints):
                dMj[joint] = dMj_trunk[:, c_j]            
            
            ###################################################################
            # Hill-equilibrium.       
            [hillEquilibriumj, Fj, activeFiberForcej, passiveFiberForcej,
             normActiveFiberLengthForcej, normFiberLengthj, fiberVelocityj] = (
             f_hillEquilibrium(akj[:, j+1], lMTj_lr, vMTj_lr, 
                               normFkj_nsc[:, j+1], normFDtj_nsc[:, j])) 
            
            ###################################################################
            # Metabolic energy rate.
            metabolicEnergyRatej = f_metabolicsBhargava(
                akj[:, j+1], akj[:, j+1], normFiberLengthj, fiberVelocityj, 
                activeFiberForcej, passiveFiberForcej, 
                normActiveFiberLengthForcej)[5]
            
            ###################################################################
            # Passive joint torques.
            passiveTorque_j = {}
            passiveTorquesj = ca.MX(nPassiveTorqueJoints, 1)
            for cj, joint in enumerate(passiveTorqueJoints):
                passiveTorque_j[joint] = f_passiveTorque[joint](
                    Qskj_nsc[joints.index(joint), j+1], 
                    Qdskj_nsc[joints.index(joint), j+1])
                passiveTorquesj[cj, 0] = passiveTorque_j[joint]
                
            linearPassiveTorqueArms_j = {}
            for joint in armJoints:
                linearPassiveTorqueArms_j[joint] = f_linearPassiveArmTorque(
                    Qskj_nsc[joints.index(joint), j+1],
                    Qdskj_nsc[joints.index(joint), j+1])
                
            if withMTP:
                linearPassiveTorqueMtp_j = {}
                for joint in mtpJoints:
                    linearPassiveTorqueMtp_j[joint] = f_linearPassiveMtpTorque(
                        Qskj_nsc[joints.index(joint), j+1],
                        Qdskj_nsc[joints.index(joint), j+1])
            
            ###################################################################
            # Cost function.
            metEnergyRateTerm = (f_NMusclesSum2(metabolicEnergyRatej) / 
                                       bodyMass)
            activationTerm = (ca.sum1(activationWeightsDM * akj[:, j+1]**2)
                              / nMuscles)
            armExcitationTerm = f_nArmJointsSum2(eArmk)             
            jointAccelerationTerm = (
                    f_nNoArmJointsSum2(Qddsj[idxNoArmJoints, j]))                
            passiveTorqueTerm = (
                    f_nPassiveTorqueJointsSum2(passiveTorquesj))       
            activationDtTerm = f_NMusclesSum2(aDtk)
            forceDtTerm = f_NMusclesSum2(normFDtj[:, j])
            armAccelerationTerm = f_nArmJointsSum2(Qddsj[idxArmJoints, j])
            
            J += ((weights['metabolicEnergyRateTerm'] * metEnergyRateTerm +
                   weights['activationTerm'] * activationTerm + 
                   weights['armExcitationTerm'] * armExcitationTerm + 
                   weights['jointAccelerationTerm'] * jointAccelerationTerm +                
                   weights['passiveTorqueTerm'] * passiveTorqueTerm + 
                   weights['controls'] * (forceDtTerm + activationDtTerm 
                          + armAccelerationTerm)) * h * B[j + 1])
            
            ###################################################################
            # Expression for the state derivatives at the collocation points.
            ap = ca.mtimes(akj, C[j+1])        
            normFp_nsc = ca.mtimes(normFkj_nsc, C[j+1])
            Qsp_nsc = ca.mtimes(Qskj_nsc, C[j+1])
            Qdsp_nsc = ca.mtimes(Qdskj_nsc, C[j+1])        
            aArmp = ca.mtimes(aArmkj, C[j+1])
            # Append collocation equations.
            # Muscle activation dynamics (implicit formulation).
            eq_constr.append((h*aDtk_nsc - ap))
            # Muscle contraction dynamics (implicit formulation)  .
            eq_constr.append((h*normFDtj_nsc[:, j] - normFp_nsc) / 
                            scalingF.to_numpy().T)
            # Skeleton dynamics (implicit formulation).
            # Position derivatives.
            eq_constr.append((h*Qdskj_nsc[:, j+1] - Qsp_nsc) / 
                             scalingQs.to_numpy().T)
            # Velocity derivatives.
            eq_constr.append((h*Qddsj_nsc[:, j] - Qdsp_nsc) / 
                            scalingQds.to_numpy().T)
            # Arm activation dynamics (explicit formulation).
            aArmDtj = f_armActivationDynamics(eArmk, aArmkj[:, j+1])
            eq_constr.append(h*aArmDtj - aArmp)
            
            ###################################################################
            # Path constraints.
            # Call external function (run inverse dynamics).
            Tj = F(ca.vertcat(QsQdskj_nsc[:, j+1], Qddsj_nsc[idxJoints4F, j]))
            
            ###################################################################
            # Null pelvis residuals.
            eq_constr.append(Tj[idxGroundPelvisJointsinF])
            
            ###################################################################
            # Implicit skeleton dynamics.
            # Muscle-driven joint torques 
            for joint in muscleDrivenJoints:                
                Fj_joint = Fj[momentArmIndices[joint]]
                mTj_joint = ca.sum1(dMj[joint]*Fj_joint) 
                passiveT_joint = passiveTorque_j[joint]
                if joint == 'lumbar_rotation' and lumbarRotStiffness != 0:
                    passiveT_joint = (passiveT_joint - lumbarRotStiffness *
                                      Qskj_nsc[idxLumRot, j+1])
                if (joint in ('hip_rotation_r', 'hip_rotation_l') and
                        hipRotStiffness != 0):
                    qHR = Qskj_nsc[joints.index(joint), j+1]
                    if hipRotSlack > 0:
                        slk = np.deg2rad(hipRotSlack)
                        dSm = 0.01  # rad, smoothing of the dead-zone corners
                        sRelu = lambda x: 0.5 * (x + ca.sqrt(x**2 + dSm**2))
                        passiveT_joint = (passiveT_joint - hipRotStiffness *
                                          (sRelu(qHR - slk) - sRelu(-qHR - slk)))
                    else:
                        passiveT_joint = (passiveT_joint -
                                          hipRotStiffness * qHR)
                if (joint in ('subtalar_angle_r', 'subtalar_angle_l') and
                        subtalarStiffness != 0):
                    passiveT_joint = (passiveT_joint - subtalarStiffness *
                                      Qskj_nsc[joints.index(joint), j+1])
                diffTj_joint = f_diffTorques(Tj[F_map['residuals'][joint]], 
                                             mTj_joint, passiveT_joint)
                eq_constr.append(diffTj_joint)
            
            # Torque-driven joint torques (arm joints)
            for cj, joint in enumerate(armJoints):
                diffTj_joint = f_diffTorques(
                    Tj[F_map['residuals'][joint]] / scalingArmE.iloc[0][joint],
                    aArmkj[cj, j+1], linearPassiveTorqueArms_j[joint] /
                    scalingArmE.iloc[0][joint])
                eq_constr.append(diffTj_joint)
                
            if withMTP:
                # Passive joint torques (mtp joints).
                for joint in mtpJoints:
                    diffTj_joint = f_diffTorques(
                        Tj[F_map['residuals'][joint]] / 
                        scalingMtpE.iloc[0][joint], 
                        0, (passiveTorque_j[joint] +  
                            linearPassiveTorqueMtp_j[joint]) /
                        scalingMtpE.iloc[0][joint])
                    eq_constr.append(diffTj_joint)          
            
            ###################################################################
            # Implicit activation dynamics.
            act1 = aDtk_nsc + akj[:, j+1] / deactivationTimeConstant
            act2 = aDtk_nsc + akj[:, j+1] / activationTimeConstant
            ineq_constr1.append(act1)
            ineq_constr2.append(act2)
            
            ###################################################################
            # Implicit contraction dynamics.
            eq_constr.append(hillEquilibriumj)
            
            ###################################################################
            # Prevent collision between body parts.
            diffCalcOrs = ca.sumsqr(Tj[idxCalcOr_r] - Tj[idxCalcOr_l])
            ineq_constr3.append(diffCalcOrs)
            diffFemurHandOrs_r = ca.sumsqr(Tj[idxFemurOr_r] - Tj[idxHandOr_r])
            ineq_constr4.append(diffFemurHandOrs_r)
            diffFemurHandOrs_l = ca.sumsqr(Tj[idxFemurOr_l] - Tj[idxHandOr_l])
            ineq_constr4.append(diffFemurHandOrs_l)
            diffTibiaOrs = ca.sumsqr(Tj[idxTibiaOr_r] - Tj[idxTibiaOr_l])
            ineq_constr5.append(diffTibiaOrs)
            diffToesOrs = ca.sumsqr(Tj[idxToesOr_r] - Tj[idxToesOr_l])
            ineq_constr6.append(diffToesOrs)

            
            ###################################################################
            # Vertical-axis ground reaction moment.
            if GRMzMode == 'each':
                GRMzTerm = Tj[idxGRMz_r]**2 + Tj[idxGRMz_l]**2
            elif GRMzMode == 'free':
                eps = 10.0   # N, avoids division by ~0 in swing (~1.6% bias at 600 N)
                Fr, Fl = Tj[idxGRF_r], Tj[idxGRF_l]
                Mr, Ml = Tj[idxGRM_r], Tj[idxGRM_l]
                Tr = (Mr[0]*Fr[0] + Mr[1]*Fr[1] + Mr[2]*Fr[2]) / (Fr[1] + eps)
                Tl = (Ml[0]*Fl[0] + Ml[1]*Fl[1] + Ml[2]*Fl[2]) / (Fl[1] + eps)
                GRMzTerm = Tr**2 + Tl**2
            elif GRMzMode in ('pelvis_each', 'pelvis_sum'):
                # My_P = My_O - z_p*Fx + x_p*Fz  (P = pelvis origin, y vertical)
                xp = Qskj_nsc[idxPelTx, j+1] + GRMzRefOffsetX
                zp = Qskj_nsc[idxPelTz, j+1]
                Fr, Fl = Tj[idxGRF_r], Tj[idxGRF_l]
                Mpr = Tj[idxGRMz_r] - zp*Fr[0] + xp*Fr[2]
                Mpl = Tj[idxGRMz_l] - zp*Fl[0] + xp*Fl[2]
                if GRMzMode == 'pelvis_each':
                    GRMzTerm = Mpr**2 + Mpl**2
                else:
                    GRMzTerm = (Mpr + Mpl)**2
            elif GRMzMode == 'sum':
                GRMzTerm = (Tj[idxGRMz_r] + Tj[idxGRMz_l])**2
            else:
                raise ValueError(f'Unknown GRMzMode: {GRMzMode}')
            J += weights['GRMzTerm'] * GRMzTerm * h * B[j + 1]

            # Separate free-moment penalty (foot-ground twisting).
            if weights['freeMomentTerm'] != 0:
                epsFM = 10.0
                FrFM, FlFM = Tj[idxGRF_r], Tj[idxGRF_l]
                MrFM, MlFM = Tj[idxGRM_r], Tj[idxGRM_l]
                TrFM = ((MrFM[0]*FrFM[0] + MrFM[1]*FrFM[1] + MrFM[2]*FrFM[2])
                        / (FrFM[1] + epsFM))
                TlFM = ((MlFM[0]*FlFM[0] + MlFM[1]*FlFM[1] + MlFM[2]*FlFM[2])
                        / (FlFM[1] + epsFM))
                J += (weights['freeMomentTerm'] * (TrFM**2 + TlFM**2) *
                      h * B[j + 1])

            # Torso yaw acceleration penalty (head/torso stabilisation).
            if weights['torsoYawAccTerm'] != 0:
                torsoYawAcc = (Qddsj_nsc[idxPelRot, j] +
                               Qddsj_nsc[idxLumRot, j])
                J += (weights['torsoYawAccTerm'] * torsoYawAcc**2 *
                      h * B[j + 1])

            # Pelvis transverse rotation excursion penalty.
            pelvisRotTerm = Qskj_nsc[idxPelRot, j+1]**2
            J += weights['pelvisRotTerm'] * pelvisRotTerm * h * B[j + 1]

            # Pelvis timing tracking (stride period = 2*tf for half cycle).
            if weights['pelvisTrackTerm'] != 0:
                dHF = (Qskj_nsc[idxHipFlex_r, j+1] -
                       Qskj_nsc[idxHipFlex_l, j+1])
                dHFdot = (Qdskj_nsc[idxHipFlex_r, j+1] -
                          Qdskj_nsc[idxHipFlex_l, j+1])
                pelTarget = (pelvisTrack_a * dHF +
                             pelvisTrack_b * dHFdot * tf / np.pi)
                J += (weights['pelvisTrackTerm'] *
                      (Qskj_nsc[idxPelRot, j+1] - pelTarget)**2 * h * B[j + 1])

            # Lumbar axial-rotation torque penalty (inverse-dynamics torque).
            if weights['lumbarTorqueTerm'] != 0:
                lumRotTorque = Tj[F_map['residuals']['lumbar_rotation']]
                J += (weights['lumbarTorqueTerm'] * lumRotTorque**2 *
                      h * B[j + 1])

        #######################################################################
        # Flatten constraint vectors.
        eq_constr = ca.vertcat(*eq_constr)
        ineq_constr1 = ca.vertcat(*ineq_constr1)
        ineq_constr2 = ca.vertcat(*ineq_constr2)
        ineq_constr3 = ca.vertcat(*ineq_constr3)
        ineq_constr4 = ca.vertcat(*ineq_constr4)
        ineq_constr5 = ca.vertcat(*ineq_constr5)
        ineq_constr6 = ca.vertcat(*ineq_constr6)
        # Create function for map construct (parallel computing).
        f_coll = ca.Function('f_coll', [tf, ak, aj, normFk, normFj, Qsk, 
                                        Qsj, Qdsk, Qdsj, aArmk, aArmj,
                                        aDtk, eArmk, normFDtj, Qddsj], 
                [eq_constr, ineq_constr1, ineq_constr2, ineq_constr3, 
                 ineq_constr4, ineq_constr5, ineq_constr6, J])     
        # Create map construct (N mesh intervals).
        f_coll_map = f_coll.map(N, parallelMode, nThreads)   
        # Call function with opti variables.
        (coll_eq_constr, coll_ineq_constr1, coll_ineq_constr2,
         coll_ineq_constr3, coll_ineq_constr4, coll_ineq_constr5,
         coll_ineq_constr6, Jall) = f_coll_map(
             finalTime, a[:, :-1], a_col, normF[:, :-1], normF_col, 
             Qs[:, :-1], Qs_col, Qds[:, :-1], Qds_col, 
             aArm[:, :-1], aArm_col, aDt, eArm, normFDt_col, Qdds_col)
        # Set constraints.    
        opti.subject_to(ca.vec(coll_eq_constr) == 0)
        opti.subject_to(ca.vec(coll_ineq_constr1) >= 0)
        opti.subject_to(
            ca.vec(coll_ineq_constr2) <= 1 / activationTimeConstant)    
        opti.subject_to(opti.bounded(0.0081, ca.vec(coll_ineq_constr3), 4))
        opti.subject_to(opti.bounded(0.0324 , ca.vec(coll_ineq_constr4), 4))
        opti.subject_to(opti.bounded(0.0121, ca.vec(coll_ineq_constr5), 4))
        opti.subject_to(opti.bounded(0.01, ca.vec(coll_ineq_constr6), 4))
                
        #######################################################################
        # Equality / continuity constraints.
        # Loop over mesh points.
        for k in range(N):
            akj2 = (ca.horzcat(a[:, k], a_col[:, k*d:(k+1)*d]))
            normFkj2 = (ca.horzcat(normF[:, k], normF_col[:, k*d:(k+1)*d]))
            Qskj2 = (ca.horzcat(Qs[:, k], Qs_col[:, k*d:(k+1)*d]))
            Qdskj2 = (ca.horzcat(Qds[:, k], Qds_col[:, k*d:(k+1)*d]))    
            aArmkj2 = (ca.horzcat(aArm[:, k], aArm_col[:, k*d:(k+1)*d]))
            
            opti.subject_to(a[:, k+1] == ca.mtimes(akj2, D))
            opti.subject_to(normF[:, k+1] == ca.mtimes(normFkj2, D))    
            opti.subject_to(Qs[:, k+1] == ca.mtimes(Qskj2, D))
            opti.subject_to(Qds[:, k+1] == ca.mtimes(Qdskj2, D))    
            opti.subject_to(aArm[:, k+1] == ca.mtimes(aArmkj2, D)) 
            
        #######################################################################
        # Periodic constraints on states.
        if gaitCycleSimulation == 'half':
            # Joint positions and velocities.
            opti.subject_to(Qs[idxPerQsJointsA ,-1] - 
                            Qs[idxPerQsJointsB, 0] == 0)
            opti.subject_to(Qds[idxPerQdsJointsA ,-1] - 
                            Qds[idxPerQdsJointsB, 0] == 0)
            opti.subject_to(Qs[idxPerOppJoints ,-1] + 
                            Qs[idxPerOppJoints, 0] == 0)
            opti.subject_to(Qds[idxPerOppJoints ,-1] + 
                            Qds[idxPerOppJoints, 0] == 0)
            # Muscle activations.
            opti.subject_to(a[:, -1] - a[idxPerMuscles, 0] == 0)
            # Tendon forces.
            opti.subject_to(normF[:, -1] - normF[idxPerMuscles, 0] == 0)
            # Arm activations.
            opti.subject_to(aArm[:, -1] - aArm[idxPerArmJoints, 0] == 0)
        elif gaitCycleSimulation == 'full':
            # Joint positions and velocities.
            opti.subject_to(Qs[idxPerQsJointsC ,-1] - 
                            Qs[idxPerQsJointsC, 0] == 0)
            opti.subject_to(Qds[: ,-1] - Qds[:, 0] == 0)
            # Muscle activations.
            opti.subject_to(a[:, -1] - a[:, 0] == 0)
            # Tendon forces.
            opti.subject_to(normF[:, -1] - normF[:, 0] == 0)
            # Arm activations.
            opti.subject_to(aArm[:, -1] - aArm[:, 0] == 0)
        
        #######################################################################
        # Average speed constraint.
        Qs_nsc = Qs * (scalingQs.to_numpy().T * np.ones((1, N+1)))
        distTraveled =  (Qs_nsc[joints.index('pelvis_tx'), -1] - 
                                Qs_nsc[joints.index('pelvis_tx'), 0])
        averageSpeed = distTraveled / finalTime
        opti.subject_to(averageSpeed - targetSpeed == 0)
        
        #######################################################################
        # Scale cost function with distance traveled.
        Jall_sc = ca.sum2(Jall)/distTraveled  
        if weights['stepStabTerm'] != 0:
            assert gaitCycleSimulation == 'half', 'stepStabTerm: half cycle only'
            Jall_sc = Jall_sc + (weights['stepStabTerm'] *
                                 (ca.exp(2 * stepStabW0 * finalTime) - 1) /
                                 (2 * stepStabW0) / distTraveled)
            print('stepStabTerm = {} | l = {} m | w0 = {:.3f} rad/s'.format(
                weights['stepStabTerm'], stepStabLength, stepStabW0))
        
        #######################################################################
        # Create NLP solver.
        opti.minimize(Jall_sc)
                
        #######################################################################
        # Solve problem.
        from utilities import solve_with_bounds
        # When using the default opti, bounds are replaced by constraints,
        # which is not what we want. This functions allows using bounds and not
        # constraints.
        w_opt, stats = solve_with_bounds(opti, tol)
        
        #######################################################################
        # Save results.
        if saveResults:               
            np.save(os.path.join(pathResults, 'w_opt.npy'), w_opt)
            np.save(os.path.join(pathResults, 'stats.npy'), stats)
        
    # %% Analyze results.
    if analyzeResults:
        if loadResults:
            w_opt = np.load(os.path.join(pathResults, 'w_opt.npy'))
            stats = np.load(os.path.join(pathResults, 'stats.npy'), 
                            allow_pickle=True).item()
            
        # Warning message if no convergence. 
        if not stats['success'] == True:
            print("WARNING: PROBLEM DID NOT CONVERGE - {}".format(
                stats['return_status']))
            
        # %% Extract optimal results.
        # Because we had to replace bounds by constraints, we cannot retrieve
        # the optimal values using opti. The order below follows the order in
        # which the opti variables were declared.
        NParameters = 1    
        finalTime_opt = w_opt[:NParameters]
        starti = NParameters    
        a_opt = (np.reshape(w_opt[starti:starti+nMuscles*(N+1)],
                                  (N+1, nMuscles))).T
        starti = starti + nMuscles*(N+1)
        a_col_opt = (np.reshape(w_opt[starti:starti+nMuscles*(d*N)],
                                      (d*N, nMuscles))).T    
        starti = starti + nMuscles*(d*N)
        normF_opt = (np.reshape(w_opt[starti:starti+nMuscles*(N+1)],
                                      (N+1, nMuscles))  ).T  
        starti = starti + nMuscles*(N+1)
        normF_col_opt = (np.reshape(w_opt[starti:starti+nMuscles*(d*N)],
                                          (d*N, nMuscles))).T
        starti = starti + nMuscles*(d*N)
        Qs_opt = (np.reshape(w_opt[starti:starti+nJoints*(N+1)],
                                   (N+1, nJoints))  ).T  
        starti = starti + nJoints*(N+1)    
        Qs_col_opt = (np.reshape(w_opt[starti:starti+nJoints*(d*N)],
                                       (d*N, nJoints))).T
        starti = starti + nJoints*(d*N)
        Qds_opt = (np.reshape(w_opt[starti:starti+nJoints*(N+1)],
                                      (N+1, nJoints)) ).T   
        starti = starti + nJoints*(N+1)    
        Qds_col_opt = (np.reshape(w_opt[starti:starti+nJoints*(d*N)],
                                          (d*N, nJoints))).T
        starti = starti + nJoints*(d*N)    
        aArm_opt = (np.reshape(w_opt[starti:starti+nArmJoints*(N+1)],
                                     (N+1, nArmJoints))).T
        starti = starti + nArmJoints*(N+1)    
        aArm_col_opt = (np.reshape(w_opt[starti:starti+nArmJoints*(d*N)],
                                         (d*N, nArmJoints))).T
        starti = starti + nArmJoints*(d*N)
        aDt_opt = (np.reshape(w_opt[starti:starti+nMuscles*N],
                              (N, nMuscles))).T
        starti = starti + nMuscles*N
        eArm_opt = (np.reshape(w_opt[starti:starti+nArmJoints*N],
                               (N, nArmJoints))).T
        starti = starti + nArmJoints*N 
        normFDt_col_opt = (np.reshape(w_opt[starti:starti+nMuscles*(d*N)],
                                            (d*N, nMuscles))).T
        starti = starti + nMuscles*(d*N)
        Qdds_col_opt = (np.reshape(w_opt[starti:starti+nJoints*(d*N)],
                                             (d*N, nJoints))).T
        starti = starti + nJoints*(d*N)
        
        assert (starti == w_opt.shape[0]), "error when extracting results"
            
        # %% Unscale some of the optimal variables.
        normF_opt_nsc = normF_opt * (scalingF.to_numpy().T * np.ones((1, N+1)))
        normF_col_opt_nsc = (
            normF_col_opt * (scalingF.to_numpy().T * np.ones((1, d*N))))  
        Qs_opt_nsc = Qs_opt * (scalingQs.to_numpy().T * np.ones((1, N+1)))
        Qs_col_opt_nsc = (
            Qs_col_opt * (scalingQs.to_numpy().T * np.ones((1, d*N))))
        Qds_opt_nsc = Qds_opt * (scalingQds.to_numpy().T * np.ones((1, N+1)))
        Qds_col_opt_nsc = (
            Qds_col_opt * (scalingQds.to_numpy().T * np.ones((1, d*N))))
        aDt_opt_nsc = aDt_opt * (scalingADt.to_numpy().T * np.ones((1, N)))
        Qdds_col_opt_nsc = (
            Qdds_col_opt * (scalingQdds.to_numpy().T * np.ones((1, d*N))))        
        normFDt_col_opt_nsc = (
            normFDt_col_opt * (scalingFDt.to_numpy().T * np.ones((1, d*N))))
        normFDt_opt_nsc = normFDt_col_opt_nsc[:,d-1::d]
        aArm_opt_nsc = aArm_opt * scalingArmE.iloc[0]['arm_rot_r']
        
        # %% Sanity check: make sure the target speed is matched.
        distTraveled_opt = (Qs_opt_nsc[joints.index('pelvis_tx'), -1] - 
                            Qs_opt_nsc[joints.index('pelvis_tx'), 0])
        averageSpeed = distTraveled_opt / finalTime_opt
        assert (np.abs(averageSpeed - targetSpeed) < 10**(-tol)), (
            "Error: Target speed constraint not satisfied")
        
        # %% Extract ground reaction forces to later identify heel-strike and
        # reconstruct a full gait cycle. Also do some sanity checks with
        # non-muscle-driven joints.
        
        # Passive torques.
        # Arms.
        linearPassiveTorqueArms_opt = np.zeros((nArmJoints, N+1))        
        for k in range(N+1):
            for cj, joint in enumerate(armJoints):
                linearPassiveTorqueArms_opt[cj, k] = f_linearPassiveArmTorque(
                    Qs_opt_nsc[joints.index(joint), k],
                    Qds_opt_nsc[joints.index(joint), k])
        if withMTP:
            # Mtps.        
            linearPassiveTorqueMtp_opt = np.zeros((nMtpJoints, N+1))
            passiveTorqueMtp_opt = np.zeros((nMtpJoints, N+1))        
            for k in range(N+1):
                for cj, joint in enumerate(mtpJoints):
                    linearPassiveTorqueMtp_opt[cj, k] = (
                        f_linearPassiveMtpTorque(
                            Qs_opt_nsc[joints.index(joint), k],
                            Qds_opt_nsc[joints.index(joint), k]))
                    passiveTorqueMtp_opt[cj, k] = f_passiveTorque[joint](
                        Qs_opt_nsc[joints.index(joint), k], 
                        Qds_opt_nsc[joints.index(joint), k])
                
        # Ground reactions forces
        QsQds_opt_nsc = np.zeros((nJoints*2, N+1))
        QsQds_opt_nsc[::2, :] = Qs_opt_nsc[idxJoints4F, :]
        QsQds_opt_nsc[1::2, :] = Qds_opt_nsc[idxJoints4F, :]
        Qdds_opt = Qdds_col_opt_nsc[:,d-1::d]
        Qdds_opt_nsc = Qdds_opt[idxJoints4F,:]       
        Tj_temp = F(ca.vertcat(QsQds_opt_nsc[:, 1], Qdds_opt_nsc[:, 0]))        
        F1_out = np.zeros((Tj_temp.shape[0], N))
        armT = np.zeros((nArmJoints, N))
        if withMTP:
            mtpT = np.zeros((nMtpJoints, N))
        for k in range(N):    
            Tj = F(ca.vertcat(QsQds_opt_nsc[:, k+1], Qdds_opt_nsc[:, k]))
            F1_out[:, k] = Tj.full().T            
            for cj, joint in enumerate(armJoints):
                armT[cj, k] = f_diffTorques(
                    F1_out[F_map['residuals'][joint], k] / 
                    scalingArmE.iloc[0][joint],
                    aArm_opt[cj, k+1], 
                    linearPassiveTorqueArms_opt[cj, k+1] /
                    scalingArmE.iloc[0][joint])
            if withMTP:
                for cj, joint in enumerate(mtpJoints):
                    mtpT[cj, k] = f_diffTorques(
                        F1_out[F_map['residuals'][joint], k] / 
                        scalingMtpE.iloc[0][joint],
                        0, 
                        (linearPassiveTorqueMtp_opt[cj, k+1] + 
                         passiveTorqueMtp_opt[cj, k+1]) /
                        scalingMtpE.iloc[0][joint])
        GRF_opt = F1_out[idxGRF, :]
        
        # Sanity checks.
        assert np.alltrue(np.abs(armT) < 10**(-tol)), (
            "Error arm torques balance")
        if withMTP:
            assert np.alltrue(np.abs(mtpT) < 10**(-tol)), (
                "error mtp torques balance")   
        
        # %% Reconstruct entire gait cycle starting at right heel-strike.
        threshold = 30
        from utilities import getIdxIC_3D      
        if gaitCycleSimulation == 'half':
            N_gaitCycle = 2*N                  
            idxIC, legIC = getIdxIC_3D(GRF_opt, threshold)
            if legIC == "undefined":
                np.disp("Problem with gait reconstruction")  
            idxIC_s = idxIC + 1 # GRF_opt at mesh points starting at k=1.
            idxIC_c = idxIC                 
            # Joint positions.
            Qs_GC = np.zeros((nJoints, N_gaitCycle))
            Qs_GC[:, :N-idxIC_s[0]] = Qs_opt_nsc[:, idxIC_s[0]:-1]
            Qs_GC[idxPerQsJointsA, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    Qs_opt_nsc[idxPerQsJointsB, :-1])
            Qs_GC[idxPerOppJoints, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    -Qs_opt_nsc[idxPerOppJoints, :-1])
            Qs_GC[joints.index('pelvis_tx'), N-idxIC_s[0]:N-idxIC_s[0]+N]  = (
                    Qs_opt_nsc[joints.index('pelvis_tx'), :-1] + 
                    Qs_opt_nsc[joints.index('pelvis_tx'), -1])
            Qs_GC[:, N-idxIC_s[0]+N:N_gaitCycle] = Qs_opt_nsc[:,:idxIC_s[0]] 
            Qs_GC[joints.index('pelvis_tx'), N-idxIC_s[0]+N:N_gaitCycle] = (
                    Qs_opt_nsc[joints.index('pelvis_tx'),:idxIC_s[0]] + 
                    2*Qs_opt_nsc[joints.index('pelvis_tx'), -1])
            if legIC == "left":
                Qs_GC[idxPerQsJointsA, :] = Qs_GC[idxPerQsJointsB, :]
                Qs_GC[idxPerOppJoints, :] = (
                        -Qs_GC[idxPerOppJoints, :])
            Qs_GC[joints.index('pelvis_tx'), :] -= (
                Qs_GC[joints.index('pelvis_tx'), 0])
            Qs_GC[idxRotJoints, :] = Qs_GC[idxRotJoints, :] * 180 / np.pi
        
            # Joint velocities.
            Qds_GC = np.zeros((nJoints, N_gaitCycle))
            Qds_GC[:, :N-idxIC_s[0]] = Qds_opt_nsc[:, idxIC_s[0]:-1]
            Qds_GC[idxPerQdsJointsA, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    Qds_opt_nsc[idxPerQdsJointsB, :-1])
            Qds_GC[idxPerQdsJointsA, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    Qds_opt_nsc[idxPerQdsJointsB, :-1])
            Qds_GC[idxPerOppJoints, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    -Qds_opt_nsc[idxPerOppJoints, :-1])
            Qds_GC[:, N-idxIC_s[0]+N:N_gaitCycle] = Qds_opt_nsc[:,:idxIC_s[0]] 
            if legIC == "left":
                Qds_GC[idxPerQdsJointsA, :] = Qds_GC[idxPerQdsJointsB, :]
                Qds_GC[idxPerOppJoints, :] = -Qds_GC[idxPerOppJoints, :]
            Qds_GC[idxRotJoints, :] = Qds_GC[idxRotJoints, :] * 180 / np.pi
            
            # Joint accelerations.        
            Qdds_GC = np.zeros((nJoints, N_gaitCycle))
            Qdds_GC[:, :N-idxIC_c[0]] = Qdds_opt[:, idxIC_c[0]:]
            Qdds_GC[idxPerQdsJointsA, N-idxIC_c[0]:N-idxIC_c[0]+N] = (
                    Qdds_opt[idxPerQdsJointsB, :])
            Qdds_GC[idxPerOppJoints, N-idxIC_c[0]:N-idxIC_c[0]+N] = (
                    -Qdds_opt[idxPerOppJoints, :])
            Qdds_GC[:, N-idxIC_c[0]+N:N_gaitCycle] = Qdds_opt[:,:idxIC_c[0]] 
            if legIC == "left":
                Qdds_GC[idxPerQdsJointsA, :] = Qdds_GC[idxPerQdsJointsB, :]
                Qdds_GC[idxPerOppJoints, :] = -Qdds_GC[idxPerOppJoints, :]
            Qdds_GC[idxRotJoints, :] = Qdds_GC[idxRotJoints, :] * 180 / np.pi
            
            # Muscle activations.
            A_GC = np.zeros((nMuscles, N_gaitCycle))
            A_GC[:, :N-idxIC_s[0]] = a_opt[:, idxIC_s[0]:-1]
            A_GC[:, N-idxIC_s[0]:N-idxIC_s[0]+N] = a_opt[idxPerMuscles, :-1]
            A_GC[:, N-idxIC_s[0]+N:N_gaitCycle] = a_opt[:,:idxIC_s[0]] 
            if legIC == "left":
                A_GC = A_GC[idxPerMuscles, :]
                
            # Tendon forces.
            F_GC = np.zeros((nMuscles, N_gaitCycle))
            F_GC[:, :N-idxIC_s[0]] = normF_opt_nsc[:, idxIC_s[0]:-1]
            F_GC[:, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                normF_opt_nsc[idxPerMuscles, :-1])
            F_GC[:, N-idxIC_s[0]+N:N_gaitCycle] = normF_opt_nsc[:,:idxIC_s[0]] 
            if legIC == "left":
                F_GC = F_GC[idxPerMuscles, :]
                
            # Tendon force derivatives.
            FDt_GC = np.zeros((nMuscles, N_gaitCycle))
            FDt_GC[:, :N-idxIC_c[0]] = normFDt_opt_nsc[:, idxIC_c[0]:]
            FDt_GC[:, N-idxIC_c[0]:N-idxIC_c[0]+N] = (
                normFDt_opt_nsc[idxPerMuscles, :])
            FDt_GC[:, N-idxIC_c[0]+N:N_gaitCycle] = (
                normFDt_opt_nsc[:,:idxIC_c[0]])
            if legIC == "left":
                FDt_GC = FDt_GC[idxPerMuscles, :]
                
            # Arm actuator activations.
            aArm_GC = np.zeros((nArmJoints, N_gaitCycle))
            aArm_GC[:, :N-idxIC_s[0]] = aArm_opt_nsc[:, idxIC_s[0]:-1]
            aArm_GC[:, N-idxIC_s[0]:N-idxIC_s[0]+N] = (
                    aArm_opt_nsc[idxPerArmJoints, :-1])
            aArm_GC[:, N-idxIC_s[0]+N:N_gaitCycle] = (
                aArm_opt_nsc[:,:idxIC_s[0]])
            if legIC == "left":
                aArm_GC = aArm_GC[idxPerArmJoints, :]
                
            # Time grid.
            tgrid = np.linspace(0, finalTime_opt[0], N+1)
            tgrid_GC = np.zeros((1, N_gaitCycle)) 
            tgrid_GC[:,:N] = tgrid[:N].T
            tgrid_GC[:,N:] = tgrid[:N].T + tgrid[-1].T
            
        elif gaitCycleSimulation == 'full':
            N_gaitCycle = N
            idxIC_c, _ = getIdxIC_3D(GRF_opt[1,:], threshold,
                                     gaitCycleSimulation)
            idxIC_s = idxIC_c + 1            
            # Joint positions.
            Qs_GC = np.zeros((nJoints, N_gaitCycle))
            Qs_GC[:, :N_gaitCycle-idxIC_s] = Qs_opt_nsc[:, idxIC_s:-1]
            pelvis_tx_offset = Qs_GC[joints.index("pelvis_tx"), 0]
            Qs_GC[joints.index("pelvis_tx"), :N-idxIC_s] -= pelvis_tx_offset
            pelvis_tx_offset_2 = (Qs_opt_nsc[joints.index("pelvis_tx"), -1] - 
                                  pelvis_tx_offset)
            Qs_GC[:, N_gaitCycle-idxIC_s:] = Qs_opt_nsc[:,:idxIC_s]
            Qs_GC[joints.index("pelvis_tx"), 
                  N-idxIC_s:N_gaitCycle] += pelvis_tx_offset_2
            Qs_GC[idxRotJoints, :] = Qs_GC[idxRotJoints, :] * 180 / np.pi
            
            # Joint velocities.
            Qds_GC = np.zeros((nJoints, N_gaitCycle))
            Qds_GC[:, :N_gaitCycle-idxIC_s] = Qds_opt_nsc[:, idxIC_s:-1]
            Qds_GC[:, N_gaitCycle-idxIC_s:] = Qds_opt_nsc[:,:idxIC_s]
            Qds_GC[idxRotJoints, :] = Qds_GC[idxRotJoints, :] * 180 / np.pi           
            
            # Joint accelerations.        
            Qdds_GC = np.zeros((nJoints, N_gaitCycle))
            Qdds_GC[:, :N_gaitCycle-idxIC_c] = Qdds_opt[:, idxIC_c:]
            Qdds_GC[:, N_gaitCycle-idxIC_c:] = Qds_opt_nsc[:,:idxIC_c]
            Qdds_GC[idxRotJoints, :] = Qdds_GC[idxRotJoints, :] * 180 / np.pi
            
            # Muscle activations.
            A_GC = np.zeros((nMuscles, N_gaitCycle))
            A_GC[:, :N_gaitCycle-idxIC_s] = a_opt[:, idxIC_s:-1]
            A_GC[:, N_gaitCycle-idxIC_s:] = a_opt[:,:idxIC_s]
            
            # Tendon forces.
            F_GC = np.zeros((nMuscles, N_gaitCycle))
            F_GC[:, :N_gaitCycle-idxIC_s] = normF_opt_nsc[:, idxIC_s:-1]
            F_GC[:, N_gaitCycle-idxIC_s:] = normF_opt_nsc[:,:idxIC_s]
            
            # Tendon force derivatives.
            FDt_GC = np.zeros((nMuscles, N_gaitCycle))
            FDt_GC[:, :N_gaitCycle-idxIC_c] = normFDt_opt_nsc[:, idxIC_c:]
            FDt_GC[:, N_gaitCycle-idxIC_c:] = normFDt_opt_nsc[:,:idxIC_c]
            
            # Arm actuator activations.
            aArm_GC = np.zeros((nArmJoints, N_gaitCycle))            
            aArm_GC[:, :N_gaitCycle-idxIC_s] = aArm_opt_nsc[:, idxIC_s:-1]
            aArm_GC[:, N_gaitCycle-idxIC_s:] = aArm_opt_nsc[:,:idxIC_s]
            
            # Time grid.
            tgrid = np.linspace(0, finalTime_opt[0], N_gaitCycle+1)
            tgrid_GC = np.zeros((1, N_gaitCycle)) 
            tgrid_GC[:,:N_gaitCycle] = tgrid[:N_gaitCycle].T
        
        # %% Compute metabolic cost of transport over entire gait cycle.   
        Qs_GC_rad = Qs_GC.copy()        
        Qs_GC_rad[idxRotJoints, :] = Qs_GC_rad[idxRotJoints, :] * np.pi/180
        Qds_GC_rad = Qds_GC.copy()        
        Qds_GC_rad[idxRotJoints, :] = Qds_GC_rad[idxRotJoints, :] * np.pi/180   
        basal_coef = 1.2
        basal_exp = 1    
        metERatePerMuscle = np.zeros((nMuscles,N_gaitCycle))
        tolMetERate = np.zeros((1,N_gaitCycle))
        actHeatRate = np.zeros((1,N_gaitCycle))
        mtnHeatRate = np.zeros((1,N_gaitCycle))
        shHeatRate = np.zeros((1,N_gaitCycle))
        mechWRate = np.zeros((1,N_gaitCycle))
        normFiberLength_GC = np.zeros((nMuscles,N_gaitCycle))
        fiberVelocity_GC = np.zeros((nMuscles,N_gaitCycle))
        actHeatRate_GC = np.zeros((nMuscles,N_gaitCycle))
        mtnHeatRate_GC = np.zeros((nMuscles,N_gaitCycle))
        shHeatRate_GC = np.zeros((nMuscles,N_gaitCycle))
        mechWRate_GC = np.zeros((nMuscles,N_gaitCycle))
        for k in range(N_gaitCycle):
            ###################################################################
            # Polynomial approximations.
            # Left leg.
            Qsk_GC_l = Qs_GC_rad[leftPolJointIdx, k]
            Qdsk_GC_l = Qds_GC_rad[leftPolJointIdx, k]
            [lMTk_GC_l, vMTk_GC_l, _] = f_polynomial['l'](Qsk_GC_l, Qdsk_GC_l)       
            # Right leg.
            Qsk_GC_r = Qs_GC_rad[rightPolJointIdx, k]
            Qdsk_GC_r = Qds_GC_rad[rightPolJointIdx, k]
            [lMTk_GC_r, vMTk_GC_r, _] = f_polynomial['r'](Qsk_GC_r, Qdsk_GC_r)
            # Trunk.
            Qsk_GC_trunk = Qs_GC_rad[trunkPolJointIdx, k]
            Qdsk_GC_trunk = Qds_GC_rad[trunkPolJointIdx, k]
            [lMTk_GC_trunk, vMTk_GC_trunk, _] = f_polynomial['trunk'](
                Qsk_GC_trunk, Qdsk_GC_trunk)
            # Both leg.
            lMTk_GC_lr = ca.vertcat(lMTk_GC_l[sidePolMuscleIdx],
                                    lMTk_GC_trunk[leftTrunkPolMuscleIdx],
                                    lMTk_GC_r[sidePolMuscleIdx],
                                    lMTk_GC_trunk[rightTrunkPolMuscleIdx])
            vMTk_GC_lr = ca.vertcat(vMTk_GC_l[sidePolMuscleIdx],
                                    vMTk_GC_trunk[leftTrunkPolMuscleIdx],
                                    vMTk_GC_r[sidePolMuscleIdx],
                                    vMTk_GC_trunk[rightTrunkPolMuscleIdx])
            
            ###################################################################
            # Derive Hill-equilibrium.       
            [hillEquilibriumk_GC, Fk_GC, activeFiberForcek_GC, 
             passiveFiberForcek_GC, normActiveFiberLengthForcek_GC, 
             normFiberLengthk_GC, fiberVelocityk_GC] = (
                 f_hillEquilibrium(A_GC[:, k], lMTk_GC_lr, vMTk_GC_lr,
                                   F_GC[:, k], FDt_GC[:, k]))   
                 
            if stats['success'] == True:
                assert np.alltrue(
                    np.abs(hillEquilibriumk_GC.full()) <= 10**(-tol)), (
                        "Error in Hill equilibrium")
                 
            normFiberLength_GC[:,k] = normFiberLengthk_GC.full().flatten()
            fiberVelocity_GC[:,k] = fiberVelocityk_GC.full().flatten()
            
            ###################################################################
            # Get metabolic energy rate.
            [actHeatRatek_GC, mtnHeatRatek_GC, 
             shHeatRatek_GC, mechWRatek_GC, _, 
             metabolicEnergyRatek_GC] = f_metabolicsBhargava(
                 A_GC[:, k], A_GC[:, k], normFiberLengthk_GC, 
                 fiberVelocityk_GC, activeFiberForcek_GC,
                 passiveFiberForcek_GC, normActiveFiberLengthForcek_GC)
                 
            metERatePerMuscle[:, k:k+1] = (
                metabolicEnergyRatek_GC.full())
                 
            # Sum over all muscles.                
            metabolicEnergyRatek_allMuscles = np.sum(
                metabolicEnergyRatek_GC.full())
            actHeatRatek_allMuscles = np.sum(actHeatRatek_GC.full())
            mtnHeatRatek_allMuscles = np.sum(mtnHeatRatek_GC.full())
            shHeatRatek_allMuscles = np.sum(shHeatRatek_GC.full())
            mechWRatek_allMuscles = np.sum(mechWRatek_GC.full())
            actHeatRate_GC[:,k] = actHeatRatek_GC.full().flatten()
            mtnHeatRate_GC[:,k] = mtnHeatRatek_GC.full().flatten()
            shHeatRate_GC[:,k] = shHeatRatek_GC.full().flatten()
            mechWRate_GC[:,k] = mechWRatek_GC.full().flatten()
            
            # Add basal rate.
            basalRatek = basal_coef*bodyMass**basal_exp
            tolMetERate[0, k] = (metabolicEnergyRatek_allMuscles + basalRatek) 
            actHeatRate[0, k] = actHeatRatek_allMuscles
            mtnHeatRate[0, k] = mtnHeatRatek_allMuscles
            shHeatRate[0, k] = shHeatRatek_allMuscles
            mechWRate[0, k] = mechWRatek_allMuscles            
            
        # Integrate.
        metERatePerMuscle_int = np.trapz(
            metERatePerMuscle, tgrid_GC)
        tolMetERate_int = np.trapz(tolMetERate, tgrid_GC)
        actHeatRate_int = np.trapz(actHeatRate, tgrid_GC)
        mtnHeatRate_int = np.trapz(mtnHeatRate, tgrid_GC)
        shHeatRate_int = np.trapz(shHeatRate, tgrid_GC)
        mechWRate_int = np.trapz(mechWRate, tgrid_GC)
        
        # Total distance traveled.
        distTraveled_GC = (Qs_GC_rad[joints.index('pelvis_tx'),-1] - 
                           Qs_GC_rad[joints.index('pelvis_tx'),0])
        
        # Cost of transport (COT).
        COT_GC = tolMetERate_int / bodyMass / distTraveled_GC
        COT_activation_GC = actHeatRate_int / bodyMass / distTraveled_GC
        COT_maintenance_GC = mtnHeatRate_int / bodyMass / distTraveled_GC
        COT_shortening_GC = shHeatRate_int / bodyMass / distTraveled_GC
        COT_mechanical_GC = mechWRate_int / bodyMass / distTraveled_GC        
        COT_perMuscle_GC = metERatePerMuscle_int / bodyMass / distTraveled_GC
        
        # %% Compute stride length and extract GRFs, GRMs, and joint torques
        # over the entire gait cycle.
        QsQds_opt_nsc_GC = np.zeros((nJoints*2, N_gaitCycle))
        QsQds_opt_nsc_GC[::2, :] = Qs_GC_rad[idxJoints4F, :]
        QsQds_opt_nsc_GC[1::2, :] = Qds_GC_rad[idxJoints4F, :]     
        Qdds_GC_rad = Qdds_GC.copy()
        Qdds_GC_rad[idxRotJoints, :] = (
            Qdds_GC_rad[idxRotJoints, :] * np.pi / 180)        
        F1_GC = np.zeros((Tj_temp.shape[0], N_gaitCycle))
        for k_GC in range(N_gaitCycle):
            Tk_GC = F(ca.vertcat(QsQds_opt_nsc_GC[:,k_GC],
                                  Qdds_GC_rad[idxJoints4F, k_GC]))
            F1_GC[:, k_GC] = Tk_GC.full().T        
        stride_length_GC = ca.norm_2(F1_GC[idxCalcOr3D_r, 0] - 
                                     F1_GC[idxCalcOr3D_r, -1]).full()[0][0]
        GRF_GC = F1_GC[idxGRF, :]
        GRM_GC = F1_GC[idxGRM, :]        
        torques_GC = F1_GC[getJointIndices(list(F_map["residuals"].keys()), 
                                           joints), :]
        
        # %% Decompose optimal cost and check that the recomputed optimal cost
        # matches the one from CasADi's stats.
        # Missing matrix B, add manually (again in case only analyzing).
        B = [-8.88178419700125e-16, 0.376403062700467, 0.512485826188421, 
             0.111111111111111]
        metabolicEnergyRateTerm_opt_all = 0
        activationTerm_opt_all = 0
        armExcitationTerm_opt_all = 0
        jointAccelerationTerm_opt_all = 0
        passiveTorqueTerm_opt_all = 0
        activationDtTerm_opt_all = 0
        forceDtTerm_opt_all = 0
        armAccelerationTerm_opt_all = 0
        h_opt = finalTime_opt / N
        for k in range(N):
            # States.
            akj_opt = (ca.horzcat(a_opt[:, k], a_col_opt[:, k*d:(k+1)*d]))
            normFkj_opt = (
                ca.horzcat(normF_opt[:, k], normF_col_opt[:, k*d:(k+1)*d]))
            normFkj_opt_nsc = (
                normFkj_opt * (scalingF.to_numpy().T * np.ones((1, d+1)))) 
            Qskj_opt = (
                ca.horzcat(Qs_opt[:, k], Qs_col_opt[:, k*d:(k+1)*d]))
            Qskj_opt_nsc = (
                Qskj_opt * (scalingQs.to_numpy().T * np.ones((1, d+1))))
            Qdskj_opt = (
                ca.horzcat(Qds_opt[:, k], Qds_col_opt[:, k*d:(k+1)*d]))
            Qdskj_opt_nsc = (
                Qdskj_opt * (scalingQds.to_numpy().T * np.ones((1, d+1))))
            # Controls.
            aDtk_opt = aDt_opt[:, k]
            aDtk_opt_nsc = aDt_opt_nsc[:, k]
            eArmk_opt = eArm_opt[:, k]
            # Slack controls.
            Qddsj_opt = Qdds_col_opt[:, k*d:(k+1)*d]
            Qddsj_opt_nsc = (
                Qddsj_opt * (scalingQdds.to_numpy().T * np.ones((1, d))))
            normFDtj_opt = normFDt_col_opt[:, k*d:(k+1)*d] 
            normFDtj_opt_nsc = (
                normFDtj_opt * (scalingFDt.to_numpy().T * np.ones((1, d))))
            # Qs and Qds are intertwined in external function.
            QsQdskj_opt_nsc = ca.DM(nJoints*2, d+1)
            QsQdskj_opt_nsc[::2, :] = Qskj_opt_nsc
            QsQdskj_opt_nsc[1::2, :] = Qdskj_opt_nsc
            # Loop over collocation points.               
            for j in range(d):
                ###############################################################
                # Passive joint torques.
                passiveTorquesj_opt = np.zeros((nPassiveTorqueJoints, 1))
                for cj, joint in enumerate(passiveTorqueJoints):
                    passiveTorquesj_opt[cj, 0] = f_passiveTorque[joint](
                        Qskj_opt_nsc[joints.index(joint), j+1], 
                        Qdskj_opt_nsc[joints.index(joint), j+1])
                
                ###############################################################
                # Polynomial approximations.
                # Left leg.
                Qsinj_opt_l = Qskj_opt_nsc[leftPolJointIdx, j+1]
                Qdsinj_opt_l = Qdskj_opt_nsc[leftPolJointIdx, j+1]
                [lMTj_opt_l, vMTj_opt_l, _] = f_polynomial['l'](Qsinj_opt_l,
                                                           Qdsinj_opt_l)       
                # Right leg.
                Qsinj_opt_r = Qskj_opt_nsc[rightPolJointIdx, j+1]
                Qdsinj_opt_r = Qdskj_opt_nsc[rightPolJointIdx, j+1]
                [lMTj_opt_r, vMTj_opt_r, _] = f_polynomial['r'](Qsinj_opt_r,
                                                           Qdsinj_opt_r)
                # Trunk.
                Qsinj_opt_trunk = Qskj_opt_nsc[trunkPolJointIdx, j+1]
                Qdsinj_opt_trunk = Qdskj_opt_nsc[trunkPolJointIdx, j+1]
                [lMTj_opt_trunk, vMTj_opt_trunk, _] = f_polynomial['trunk'](
                    Qsinj_opt_trunk, Qdsinj_opt_trunk)
                # Both legs        .
                lMTj_opt_lr = ca.vertcat(
                    lMTj_opt_l[sidePolMuscleIdx],
                    lMTj_opt_trunk[leftTrunkPolMuscleIdx],
                    lMTj_opt_r[sidePolMuscleIdx],
                    lMTj_opt_trunk[rightTrunkPolMuscleIdx])
                vMTj_opt_lr = ca.vertcat(
                    vMTj_opt_l[sidePolMuscleIdx],
                    vMTj_opt_trunk[leftTrunkPolMuscleIdx],
                    vMTj_opt_r[sidePolMuscleIdx],
                    vMTj_opt_trunk[rightTrunkPolMuscleIdx],)
                
                ###############################################################
                # Derive Hill-equilibrium.
                [hillEquilibriumj_opt, Fj_opt, activeFiberForcej_opt, 
                 passiveFiberForcej_opt, normActiveFiberLengthForcej_opt, 
                 normFiberLengthj_opt, fiberVelocityj_opt] = (
                     f_hillEquilibrium(
                         akj_opt[:, j+1], lMTj_opt_lr, vMTj_opt_lr,
                         normFkj_opt_nsc[:, j+1], normFDtj_opt_nsc[:, j]))  
                
                ###############################################################
                # Get metabolic energy rate.
                [actHeatRatej_opt, mtnHeatRatej_opt, 
                 shHeatRatej_opt, mechWRatej_opt, _, 
                 metabolicEnergyRatej_opt] = f_metabolicsBhargava(
                     akj_opt[:, j+1], akj_opt[:, j+1], 
                     normFiberLengthj_opt, fiberVelocityj_opt, 
                     activeFiberForcej_opt, passiveFiberForcej_opt,
                     normActiveFiberLengthForcej_opt)
                
                ###############################################################
                # Cost function terms.
                activationTerm_opt = (
                    ca.sum1(activationWeightsDM * akj_opt[:, j+1]**2)
                    / nMuscles)
                jointAccelerationTerm_opt = f_nNoArmJointsSum2(
                    Qddsj_opt[idxNoArmJoints, j])          
                passiveTorqueTerm_opt = f_nPassiveTorqueJointsSum2(
                    passiveTorquesj_opt)     
                activationDtTerm_opt = f_NMusclesSum2(aDtk_opt)
                forceDtTerm_opt = f_NMusclesSum2(normFDtj_opt[:, j])
                armAccelerationTerm_opt = f_nArmJointsSum2(
                    Qddsj_opt[idxArmJoints, j])
                armExcitationTerm_opt = f_nArmJointsSum2(eArmk_opt) 
                metabolicEnergyRateTerm_opt = (
                    f_NMusclesSum2(metabolicEnergyRatej_opt) / bodyMass)
                
                metabolicEnergyRateTerm_opt_all += (
                    weights['metabolicEnergyRateTerm'] * 
                    metabolicEnergyRateTerm_opt * h_opt * B[j + 1] / 
                    distTraveled_opt)
                activationTerm_opt_all += (
                    weights['activationTerm'] * activationTerm_opt * 
                    h_opt * B[j + 1] / distTraveled_opt)
                armExcitationTerm_opt_all += (
                    weights['armExcitationTerm'] * armExcitationTerm_opt * 
                    h_opt * B[j + 1] / distTraveled_opt)
                jointAccelerationTerm_opt_all += (
                    weights['jointAccelerationTerm'] * 
                    jointAccelerationTerm_opt * h_opt * B[j + 1] / 
                    distTraveled_opt)
                passiveTorqueTerm_opt_all += (
                    weights['passiveTorqueTerm'] * passiveTorqueTerm_opt * 
                    h_opt * B[j + 1] / distTraveled_opt)
                activationDtTerm_opt_all += (
                    weights['controls'] * activationDtTerm_opt * h_opt * 
                    B[j + 1] / distTraveled_opt)
                forceDtTerm_opt_all += (
                    weights['controls'] * forceDtTerm_opt * h_opt * 
                    B[j + 1] / distTraveled_opt)
                armAccelerationTerm_opt_all += (
                    weights['controls'] * armAccelerationTerm_opt * 
                    h_opt * B[j + 1] / distTraveled_opt)
        
        objective_terms = {
            "metabolicEnergyRateTerm": metabolicEnergyRateTerm_opt_all.full(),
            "activationTerm": activationTerm_opt_all.full(),
            "armExcitationTerm": armExcitationTerm_opt_all.full(),
            "jointAccelerationTerm": jointAccelerationTerm_opt_all.full(),
            "passiveTorqueTerm": passiveTorqueTerm_opt_all.full(),
            "activationDtTerm": activationDtTerm_opt_all.full(),
            "forceDtTerm": forceDtTerm_opt_all.full(),
            "armAccelerationTerm": armAccelerationTerm_opt_all.full()}
        if weights['stepStabTerm'] != 0:
            objective_terms["stepStabTerm"] = np.array([[float(
                weights['stepStabTerm'] *
                (np.exp(2 * stepStabW0 * float(finalTime_opt)) - 1) /
                (2 * stepStabW0) / float(distTraveled_opt))]])


        
        JAll_opt = (metabolicEnergyRateTerm_opt_all.full() +
                     activationTerm_opt_all.full() + 
                     armExcitationTerm_opt_all.full() +
                     jointAccelerationTerm_opt_all.full() + 
                     passiveTorqueTerm_opt_all.full() + 
                     activationDtTerm_opt_all.full() + 
                     forceDtTerm_opt_all.full() + 
                     armAccelerationTerm_opt_all.full())

        # objective_terms["GRMzTerm"] = (
        #     stats['iterations']['obj'][-1] - JAll_opt[0][0])
 
        if (stats['success'] == True and weights['GRMzTerm'] == 0
                and weights['pelvisRotTerm'] == 0
                and weights['pelvisTrackTerm'] == 0
                and weights['lumbarTorqueTerm'] == 0
                and weights['freeMomentTerm'] == 0
                and weights['torsoYawAccTerm'] == 0
                and weights['stepStabTerm'] == 0):
            assert np.alltrue(
                    np.abs(JAll_opt[0][0] - stats['iterations']['obj'][-1])
                    <= 1e-6), "decomposition cost"
        
        # %% Write motion files for visualization in OpenSim GUI.
        if writeMotionFiles:        
            muscleLabels = [bothSidesMuscle + '/activation' 
                            for bothSidesMuscle in bothSidesMuscles]        
            labels = ['time'] + joints + muscleLabels
            data = np.concatenate((tgrid_GC.T, Qs_GC.T, A_GC.T), axis=1)             
            from utilities import numpy_to_storage
            numpy_to_storage(labels, data, 
                             os.path.join(pathResults,'motion.mot'), 
                             datatype='IK')            
            # Compute center of pressure (COP) and free torque (freeT).
            from utilities import getCOP
            COPr_GC, freeTr_GC = getCOP(GRF_GC[:3,:], GRM_GC[:3,:])
            COPl_GC, freeTl_GC = getCOP(GRF_GC[3:,:], GRM_GC[3:,:])        
            COP_GC = np.concatenate((COPr_GC, COPl_GC))
            freeT_GC = np.concatenate((freeTr_GC, freeTl_GC))
            # Post-processing.
            GRF_GC_toPrint = np.copy(GRF_GC)
            COP_GC_toPrint = np.copy(COP_GC)
            freeT_GC_toPrint = np.copy(freeT_GC)            
            idx_r = np.argwhere(GRF_GC_toPrint[1, :] < 30)
            for tr in range(idx_r.shape[0]):
                GRF_GC_toPrint[:3, idx_r[tr, 0]] = 0
                COP_GC_toPrint[:3, idx_r[tr, 0]] = 0
                freeT_GC_toPrint[:3, idx_r[tr, 0]] = 0
            idx_l = np.argwhere(GRF_GC_toPrint[4, :] < 30)
            for tl in range(idx_l.shape[0]):
                GRF_GC_toPrint[3:, idx_l[tl, 0]] = 0
                COP_GC_toPrint[3:, idx_l[tl, 0]] = 0
                freeT_GC_toPrint[3:, idx_l[tl, 0]] = 0         
            grf_cop_Labels = [
                'r_ground_force_vx', 'r_ground_force_vy', 'r_ground_force_vz',
                'r_ground_force_px', 'r_ground_force_py', 'r_ground_force_pz',
                'l_ground_force_vx', 'l_ground_force_vy', 'l_ground_force_vz',
                'l_ground_force_px', 'l_ground_force_py', 'l_ground_force_pz']            
            grmLabels = [
                'r_ground_torque_x', 'r_ground_torque_y', 'r_ground_torque_z',
                'l_ground_torque_x', 'l_ground_torque_y', 'l_ground_torque_z']
            GRFNames = ['GRF_x_r', 'GRF_y_r', 'GRF_z_r',
                        'GRF_x_l','GRF_y_l', 'GRF_z_l']                         
            grLabels = grf_cop_Labels + grmLabels      
            labels = ['time'] + grLabels
            data = np.concatenate(
                (tgrid_GC.T, GRF_GC_toPrint[:3,:].T, COP_GC_toPrint[:3,:].T, 
                 GRF_GC_toPrint[3:,:].T, COP_GC_toPrint[3:,:].T, 
                 freeT_GC_toPrint.T), axis=1)
            numpy_to_storage(labels, data,
                             os.path.join(pathResults, 'GRF.mot'), 
                             datatype='GRF')
            
        # %% Save optimal trajectories for further analysis.
        if saveOptimalTrajectories: 
            if not os.path.exists(os.path.join(pathTrajectories,
                                               'optimaltrajectories.npy')): 
                    optimaltrajectories = {}
            else:  
                optimaltrajectories = np.load(
                        os.path.join(pathTrajectories,
                                     'optimaltrajectories.npy'),
                        allow_pickle=True)   
                optimaltrajectories = optimaltrajectories.item()                
            GC_percent = np.linspace(1, 100, N_gaitCycle)            
            optimaltrajectories[case] = {
                                'coordinate_values': Qs_GC, 
                                'coordinate_speeds': Qds_GC, 
                                'coordinate_accelerations': Qdds_GC,
                                'muscle_activations': A_GC,
                                'arm_activations': aArm_GC,
                                'joint_torques': torques_GC,
                                'GRF': GRF_GC,
                                'GRM': GRM_GC,
                                'stats': stats['success'],
                                'return_status': stats.get('return_status', ''),
                                'unified_return_status': stats.get('unified_return_status', ''),
                                'time': tgrid_GC,
                                'norm_fiber_lengths': normFiberLength_GC,
                                'fiber_velocity': fiberVelocity_GC,
                                'joints': joints,
                                'muscles': bothSidesMuscles,
                                'mtp_joints': mtpJoints,
                                'GRF_labels': GRFNames,
                                'COT': COT_GC[0],
                                'COT_perMuscle': COT_perMuscle_GC,
                                'GC_percent': GC_percent,
                                'objective': stats['iterations']['obj'][-1],
                                'objective_terms': objective_terms,
                                'iter_count': stats['iter_count'],
                                "stride_length": stride_length_GC}              
            np.save(os.path.join(pathTrajectories, 'optimaltrajectories.npy'),
                    optimaltrajectories)