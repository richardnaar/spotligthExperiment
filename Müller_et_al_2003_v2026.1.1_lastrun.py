#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
This experiment was created using PsychoPy3 Experiment Builder (v2026.1.1),
    on detsember 13, 2026, at 22:16
If you publish work using this script the most relevant publication is:

    Peirce J, Gray JR, Simpson S, MacAskill M, Höchenberger R, Sogo H, Kastman E, Lindeløv JK. (2019) 
        PsychoPy2: Experiments in behavior made easy Behav Res 51: 195. 
        https://doi.org/10.3758/s13428-018-01193-y

"""

# --- Import packages ---
from psychopy import locale_setup
from psychopy import prefs
from psychopy import plugins
plugins.activatePlugins()
from psychopy import sound, gui, visual, core, data, event, logging, clock, colors, layout, hardware, iohub
from psychopy.tools import environmenttools
from psychopy.constants import (
    NOT_STARTED, STARTED, PLAYING, PAUSED, STOPPED, STOPPING, FINISHED, PRESSED, 
    RELEASED, FOREVER, priority
)

import numpy as np  # whole numpy lib is available, prepend 'np.'
from numpy import (sin, cos, tan, log, log10, pi, average,
                   sqrt, std, deg2rad, rad2deg, linspace, asarray)
from numpy.random import random, randint, normal, shuffle, choice as randchoice
import os  # handy system and path functions
import sys  # to get file system encoding

import psychopy.iohub as io
from psychopy.hardware import keyboard
from psychopy.hardware.eyetracker import EyetrackerControl
from psychopy.hardware.eyetracker import EyetrackerCalibration

# --- Setup global variables (available in all functions) ---
# create a device manager to handle hardware (keyboards, mice, mirophones, speakers, etc.)
deviceManager = hardware.DeviceManager()
# ensure that relative paths start from the same directory as this script
_thisDir = os.path.dirname(os.path.abspath(__file__))
# store info about the experiment session
psychopyVersion = '2026.1.1'
expName = 'Müller_et_al_2003_v2026.1.1_123'  # from the Builder filename that created this script
expVersion = ''
# a list of functions to run when the experiment ends (starts off blank)
runAtExit = []
# information about this experiment
expInfo = {
    'participant': f"{randint(0, 999999):06.0f}",
    'refreshRate': ['60','120', '180', '240'],
    'translation': ['ENG','EST'],
    'EEG': ['0','1'],
    'port address': '0x3FF8',
    'testRun': ['0','1'],
    'volume': '0.75',
    'eyeTracker': [0,1],
    'eogCalib': [0,1],
    'maxLum': '0.5',
    'lightTrig': [1,0],
    'trainingSession': [0,1],
    'date|hid': data.getDateStr(),
    'expName|hid': expName,
    'expVersion|hid': expVersion,
    'psychopyVersion|hid': psychopyVersion,
}

# --- Define some variables which will change depending on pilot mode ---
'''
To run in pilot mode, either use the run/pilot toggle in Builder, Coder and Runner, 
or run the experiment with `--pilot` as an argument. To change what pilot 
#mode does, check out the 'Pilot mode' tab in preferences.
'''
# work out from system args whether we are running in pilot mode
PILOTING = core.setPilotModeFromArgs()
# start off with values from experiment settings
_fullScr = True
_winSize = [1920, 1079]
# if in pilot mode, apply overrides according to preferences
if PILOTING:
    # force windowed mode
    if prefs.piloting['forceWindowed']:
        _fullScr = False
        # set window size
        _winSize = prefs.piloting['forcedWindowSize']
    # replace default participant ID
    if prefs.piloting['replaceParticipantID']:
        expInfo['participant'] = 'pilot'

def showExpInfoDlg(expInfo):
    """
    Show participant info dialog.
    Parameters
    ==========
    expInfo : dict
        Information about this experiment.
    
    Returns
    ==========
    dict
        Information about this experiment.
    """
    # show participant info dialog
    dlg = gui.DlgFromDict(
        dictionary=expInfo, sortKeys=False, title=expName, alwaysOnTop=True
    )
    if dlg.OK == False:
        core.quit()  # user pressed cancel
    # return expInfo
    return expInfo


def setupData(expInfo, dataDir=None):
    """
    Make an ExperimentHandler to handle trials and saving.
    
    Parameters
    ==========
    expInfo : dict
        Information about this experiment, created by the `setupExpInfo` function.
    dataDir : Path, str or None
        Folder to save the data to, leave as None to create a folder in the current directory.    
    Returns
    ==========
    psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    """
    # remove dialog-specific syntax from expInfo
    for key, val in expInfo.copy().items():
        newKey, _ = data.utils.parsePipeSyntax(key)
        expInfo[newKey] = expInfo.pop(key)
    
    # data file name stem = absolute path + name; later add .psyexp, .csv, .log, etc
    if dataDir is None:
        dataDir = _thisDir
    filename = u'data/%s_%s_%s_%s' % (expInfo['participant'], expInfo['trainingSession'], expName, expInfo['date'])
    # make sure filename is relative to dataDir
    if os.path.isabs(filename):
        dataDir = os.path.commonprefix([dataDir, filename])
        filename = os.path.relpath(filename, dataDir)
    
    # an ExperimentHandler isn't essential but helps with data saving
    thisExp = data.ExperimentHandler(
        name=expName, version=expVersion,
        extraInfo=expInfo, runtimeInfo=None,
        originPath='C:\\Users\\richard1\\OneDrive - Tartu Ülikool\\Otse UT arvutist\\Dokumendid\\0dokumendid\\dok\\TARU\\PROJEKTID\\EEGManyLabs\\Task\\spotlight_replication\\Müller_et_al_2003_v2026.1.1_lastrun.py',
        savePickle=True, saveWideText=True,
        dataFileName=dataDir + os.sep + filename, sortColumns='time'
    )
    # store pilot mode in data file
    thisExp.addData('piloting', PILOTING, priority=priority.LOW)
    thisExp.setPriority('thisRow.t', priority.CRITICAL)
    thisExp.setPriority('expName', priority.LOW)
    # return experiment handler
    return thisExp


def setupLogging(filename):
    """
    Setup a log file and tell it what level to log at.
    
    Parameters
    ==========
    filename : str or pathlib.Path
        Filename to save log file and data files as, doesn't need an extension.
    
    Returns
    ==========
    psychopy.logging.LogFile
        Text stream to receive inputs from the logging system.
    """
    # set how much information should be printed to the console / app
    if PILOTING:
        logging.console.setLevel(
            prefs.piloting['pilotConsoleLoggingLevel']
        )
    else:
        logging.console.setLevel('warning')
    # save a log file for detail verbose info
    logFile = logging.LogFile(filename+'.log')
    if PILOTING:
        logFile.setLevel(
            prefs.piloting['pilotLoggingLevel']
        )
    else:
        logFile.setLevel(
            logging.getLevel('info')
        )
    
    return logFile


def setupWindow(expInfo=None, win=None):
    """
    Setup the Window
    
    Parameters
    ==========
    expInfo : dict
        Information about this experiment, created by the `setupExpInfo` function.
    win : psychopy.visual.Window
        Window to setup - leave as None to create a new window.
    
    Returns
    ==========
    psychopy.visual.Window
        Window in which to run this experiment.
    """
    if PILOTING:
        logging.debug('Fullscreen settings ignored as running in pilot mode.')
    
    if win is None:
        # if not given a window to setup, make one
        win = visual.Window(
            size=_winSize, fullscr=_fullScr, screen=0,
            winType='pyglet', allowGUI=False, allowStencil=False,
            monitor='spotlight', color=[-1,-1,-1], colorSpace='rgb',
            backgroundImage='', backgroundFit='none',
            blendMode='avg', useFBO=True,
            units='deg',
            checkTiming=False  # we're going to do this ourselves in a moment
        )
    else:
        # if we have a window, just set the attributes which are safe to set
        win.color = [-1,-1,-1]
        win.colorSpace = 'rgb'
        win.backgroundImage = ''
        win.backgroundFit = 'none'
        win.units = 'deg'
    if expInfo is not None:
        # get/measure frame rate if not already in expInfo
        if win._monitorFrameRate is None:
            win._monitorFrameRate = win.getActualFrameRate(infoMsg='Attempting to measure frame rate of screen, please wait...')
        expInfo['frameRate'] = win._monitorFrameRate
    win.hideMessage()
    if PILOTING:
        # show a visual indicator if we're in piloting mode
        if prefs.piloting['showPilotingIndicator']:
            win.showPilotingIndicator()
        # always show the mouse in piloting mode
        if prefs.piloting['forceMouseVisible']:
            win.mouseVisible = True
    
    return win


def setupDevices(expInfo, thisExp, win):
    """
    Setup whatever devices are available (mouse, keyboard, speaker, eyetracker, etc.) and add them to 
    the device manager (deviceManager)
    
    Parameters
    ==========
    expInfo : dict
        Information about this experiment, created by the `setupExpInfo` function.
    thisExp : psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    win : psychopy.visual.Window
        Window in which to run this experiment.
    Returns
    ==========
    bool
        True if completed successfully.
    """
    # --- Setup input devices ---
    ioConfig = {}
    # setup eyetracking
    ioConfig['eyetracker.hw.mouse.EyeTracker'] = {
        'name': 'tracker',
        'controls': {
            'move': [],
            'blink':['MIDDLE_BUTTON'],
            'saccade_threshold': 0.5,
        },
    }
    
    # Setup iohub keyboard
    ioConfig['Keyboard'] = dict(use_keymap='psychopy')
    
    # Setup iohub experiment
    ioConfig['Experiment'] = dict(filename=thisExp.dataFileName)
    
    # Start ioHub server
    ioServer = io.launchHubServer(window=win, **ioConfig)
    
    # store ioServer object in the device manager
    deviceManager.ioServer = ioServer
    deviceManager.devices['eyetracker'] = ioServer.getDevice('tracker')
    
    # create a default keyboard (e.g. to check for escape)
    if deviceManager.getDevice('defaultKeyboard') is None:
        deviceManager.addDevice(
            deviceClass='keyboard', deviceName='defaultKeyboard', backend='iohub'
        )
    # return True if completed successfully
    return True

def pauseExperiment(thisExp, win=None, timers=[], currentRoutine=None):
    """
    Pause this experiment, preventing the flow from advancing to the next routine until resumed.
    
    Parameters
    ==========
    thisExp : psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    win : psychopy.visual.Window
        Window for this experiment.
    timers : list, tuple
        List of timers to reset once pausing is finished.
    currentRoutine : psychopy.data.Routine
        Current Routine we are in at time of pausing, if any. This object tells PsychoPy what Components to pause/play/dispatch.
    """
    # if we are not paused, do nothing
    if thisExp.status != PAUSED:
        return
    
    # start a timer to figure out how long we're paused for
    pauseTimer = core.Clock()
    # pause any playback components
    if currentRoutine is not None:
        for comp in currentRoutine.getPlaybackComponents():
            comp.pause()
    # make sure we have a keyboard
    defaultKeyboard = deviceManager.getDevice('defaultKeyboard')
    if defaultKeyboard is None:
        defaultKeyboard = deviceManager.addKeyboard(
            deviceClass='keyboard',
            deviceName='defaultKeyboard',
            backend='ioHub',
        )
    # run a while loop while we wait to unpause
    while thisExp.status == PAUSED:
        # check for quit (typically the Esc key)
        if defaultKeyboard.getKeys(keyList=['escape']):
            endExperiment(thisExp, win=win)
        # dispatch messages on response components
        if currentRoutine is not None:
            for comp in currentRoutine.getDispatchComponents():
                comp.device.dispatchMessages()
        # sleep 1ms so other threads can execute
        clock.time.sleep(0.001)
    # if stop was requested while paused, quit
    if thisExp.status == FINISHED:
        endExperiment(thisExp, win=win)
    # resume any playback components
    if currentRoutine is not None:
        for comp in currentRoutine.getPlaybackComponents():
            comp.play()
    # reset any timers
    for timer in timers:
        timer.addTime(-pauseTimer.getTime())


def run(expInfo, thisExp, win, globalClock=None, thisSession=None):
    """
    Run the experiment flow.
    
    Parameters
    ==========
    expInfo : dict
        Information about this experiment, created by the `setupExpInfo` function.
    thisExp : psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    psychopy.visual.Window
        Window in which to run this experiment.
    globalClock : psychopy.core.clock.Clock or None
        Clock to get global time from - supply None to make a new one.
    thisSession : psychopy.session.Session or None
        Handle of the Session object this experiment is being run from, if any.
    """
    # enter 'rush' mode (raise CPU priority)
    if not PILOTING:
        core.rush(enable=True)
    # mark experiment as started
    thisExp.status = STARTED
    # update experiment info
    expInfo['date'] = data.getDateStr()
    expInfo['expName'] = expName
    expInfo['expVersion'] = expVersion
    expInfo['psychopyVersion'] = psychopyVersion
    # make sure window is set to foreground to prevent losing focus
    win.winHandle.activate()
    # make sure variables created by exec are available globally
    exec = environmenttools.setExecEnvironment(globals())
    # get device handles from dict of input devices
    ioServer = deviceManager.ioServer
    # get/create a default keyboard (e.g. to check for escape)
    defaultKeyboard = deviceManager.getDevice('defaultKeyboard')
    if defaultKeyboard is None:
        deviceManager.addDevice(
            deviceClass='keyboard', deviceName='defaultKeyboard', backend='ioHub'
        )
    eyetracker = deviceManager.getDevice('eyetracker')
    # make sure we're running in the directory for this experiment
    os.chdir(_thisDir)
    # get filename from ExperimentHandler for convenience
    filename = thisExp.dataFileName
    frameTolerance = 0.001  # how close to onset before 'same' frame
    endExpNow = False  # flag for 'escape' or other condition => quit the exp
    # get frame duration from frame rate in expInfo
    if 'frameRate' in expInfo and expInfo['frameRate'] is not None:
        frameDur = 1.0 / round(expInfo['frameRate'])
    else:
        frameDur = 1.0 / 60.0  # could not measure, so guess
    
    # Start Code - component code to be run after the window creation
    
    # --- Initialize components for Routine "setup" ---
    # Run 'Begin Experiment' code from define_vars
    # core.rush(True, realtime=True)
    import copy
    
    # Please change the settings below
    # initialize 'Speaker'
    #deviceManager.addDevice(
    #    deviceName='Speaker',
    #    index=9.0, # Most probably needs to be changed
    #    name='Speakers (Realtek(R) Audio)', # # Most probably needs to be changed, e.g. Speakers (Realtek(R) Audio)  Headphones (Realtek(R) Audio) Headphones (LE_WH-1000XM3) etc
    #    deviceClass='psychopy.hardware.speaker.SpeakerDevice',
    #    resample=True,
    #    latencyClass=1,
    #)
    
    deviceManager.addDevice(
        deviceName='Speaker',
        index=None, # Most probably needs to be changed
        name=None, # # Most probably needs to be changed, e.g. Speakers (Realtek(R) Audio)  Headphones (Realtek(R) Audio) Headphones (LE_WH-1000XM3)
        deviceClass='psychopy.hardware.speaker.SpeakerDevice',
        resample=True,
        latencyClass=1,
    )
    
    mySound = sound.Sound('A', stereo=True, hamming=True, secs=0.100, speaker='Speaker', name='mySound')
    
    if expInfo['eyeTracker']:
        trainingList = ['experiment','training']
    
    if expInfo['EEG'] == '1':
        print('Set port')
        from psychopy import parallel
        try:
            port_address = int(expInfo['port address'], 0)   # '0' base allows both hex & decimal
            port = parallel.ParallelPort(address=port_address)
            port.setData(0)
            print(f"Parallel port initialized at {hex(port_address)}")
        except ValueError:
            print(f"Invalid port address: {expInfo['port address']}")
        except Exception as e:
            print(f"Error initializing parallel port: {e}")
    
    #trigdic = {
    #    'start': '1', 
    #    'notStart': '0', 
    #    '1+2': '1100', 
    #    '1+3': '1010', 
    #    '2+4': '0101', 
    #    '3+4': '0011', 
    #    'left': '0', 
    #    'right': '1', 
    #    'notResp': '0', 
    #    'resp': '1'
    #    }
    
    trigdic = {
        'start': '11',  
        'resp': '00', 
        'calib': '10',
        'trianing': '1',
        'experiment': '0',
        '1+2': '1100', 
        '1+3': '1010', 
        '2+4': '0101', 
        '3+4': '0011', 
        '0': '0001',# positions from left to right
        '1': '0010',
        '2': '0100',
        '3': '1000',
        '4': '1101',
        '5': '1110',
        '6': '1111'
        }
    
    trigdiclight = {
        '1+2': '12', 
        '1+3': '36', 
        '2+4': '60', 
        '3+4': '84', 
        'test': '102',
        '0': '120',# positions from left to right
        '1': '144',
        '2': '168',
        '3': '192',
        '4': '216',
        '5': '240',
        '6': '264'
    }
    
    
    trigN = str()
    
    def sendTrigger(t, trigN, EEG, trigDur):
        if str(EEG) == '1':
            if t < trigDur and t > 0:  # send trigger for 50 ms and do not send the trigger before next flip time
                port.setData(int(trigN, 2)) 
            else:
                port.setData(0)
    
    if expInfo['trainingSession']:
        instrFile = 'translations/translation_training_'+ expInfo['translation'].lower()+'.xlsx'
    else:
        instrFile = 'translations/translation_'+ expInfo['translation'].lower()+'.xlsx'
    
    # Multiplier that scales the presentation times if the refresh rate is not 60
    frameConst = int(expInfo['refreshRate'])/60 
    
    # This is to sync at 533.3(3) ms after the start of the presentation
    startFrame = 390 * frameConst 
    
    # Waiting response after each presentation for that amount of time 
    # Meaning that the "blank period" is this + whatever gets defined in iti routine
    waitRespTime = 1 
    
    # NB! Actual stimulus duration is stimDur - waitRespTime 
    stimDur = 3.1 + waitRespTime # stimDur = 4.1 # (e.g. 186 + 60 frames with 60 Hz)
    
    k = 0.85 # Just a scaler for rescaling the sizes 
    k2 = 1.65
    boxSize = (2.5*k2, 3.2*k2) # 2.5, 3.2
    symbolSize = (boxSize[0]*k, boxSize[1]*k) # Should scale down compared to boxes (if tranparent)?
    # symbolSize = (2.5*k, 3.2*k) 
    
    # Distance from centre to the edge of the stimuli in deg
    ecc = [3, 8] # 5.25, 10.25 x (4 or 9) + (width of the stimulus (2.5 deg) / 2) or 3/8
    # List of box positions 
    xys = [(ecc[1]*-1,0), (ecc[0]*-1,0),(ecc[0],0), (ecc[1],0)] 
    
    mLum = float(expInfo['maxLum'])
    
    # Array of place holder boxes to be presented on screen
    rects = visual.ElementArrayStim(
        win, name = 'rects', units='deg', 
        fieldPos=(0.0, 0.0), fieldSize=(3, 4), fieldShape='square', 
        nElements=4, sizes= boxSize, xys=xys, 
        colors= ([mLum, mLum, mLum]), colorSpace='rgb', opacities=1, oris=0, # ([1.0, 1.0, 1.0]) 
        sfs=0, contrs=[1, 1,1,1], phases=0, elementTex='sqr',
        elementMask=None, texRes=48, interpolate=True, 
        autoLog=None, maskParams=None
    )
    
    # Make a keyboard object
    kb = keyboard.Keyboard()
    
    # List of images used
    imageArray = [
        'stimuli/rect_ur.png',
        'stimuli/rect_dr.png',
        'stimuli/rect_dl.png',
        'stimuli/rect_ul.png',
        'stimuli/rect_target.png'
    ]
    
    # test approach: 24-08-26 START
    
    # Preload every symbol at every possible location.
    # stim_bank[position][symbol]
    stim_bank = []
    
    for pos_idx, pos in enumerate(xys):
        position_stims = []
    
        for symbol_idx, image_file in enumerate(imageArray):
            stim = visual.ImageStim(
                win=win,
                name=f'preloaded_{pos_idx}_{symbol_idx}',
                units='deg',
                image=image_file,
                mask=None,
                anchor='center',
                ori=0.0,
                pos=pos,
                size=symbolSize,
                color=[1, 1, 1],
                colorSpace='rgb',
                opacity=1,
                flipHoriz=False,
                flipVert=False,
                texRes=128,
                interpolate=True,
                autoLog=False
            )
    
            position_stims.append(stim)
    
        stim_bank.append(position_stims)
    
    # test approach: 24-08-26 END
    
    # 4x as many target stimuli in the set should give 
    # (random sampling without replacement) aprox. 70% trials with 1-3 target pairs
    randImage = [0,1,2,3,4,4,4,4] # Each number represents a symbol (4 == target)
    shuffle(randImage) # Shuffle the pool for the first round
    
    # A set with no targets (to replace targets if minimum interval of 905 ms have not eceeded after presenting the last target pair)
    nonTargetSet = imageArray[0:4] 
    
    # This helps with data entries (see the code component in the trial routine)
    def addData(rt, isPair, sndFeedback_save, fb_pairs_save, trials, nrOfEntries, slowedDowntrials,isTraining, accuracy):
    #    if nrOfEntries > 0:
    #        thisExp.nextEntry()
        thisExp.nextEntry()
        thisExp.addData('hand', save_hand)
        thisExp.addData('RT', rt) 
        thisExp.addData('targetPair', isPair)
        thisExp.addData('absNumOfTrials', trials)
        thisExp.addData('accuracy', accuracy)
        thisExp.addData('slowTrial', slowedDowntrials)
        thisExp.addData('sndFeedback', sndFeedback_save)
        thisExp.addData('sndPairs', fb_pairs_save)
        thisExp.addData('isTraining', isTraining)
    
    # Frame flipping schedule
    flipAfterOriginal = [4, 7, 3, 5] # Flip after that many frames (on 60 hz monitor)
    flipAfterEvery = [element * frameConst for element in flipAfterOriginal] # Multiply with the scaler
    
    # Chec if opacity of the box needs to be turned up (see the code component in the trial routine)
    def checkOpaStatus(opas, flipAfterEvery, frameNow):
        for opai in range(0, len(opas)):
            if frameNow % flipAfterEvery[opai] == 0:
                opas[opai] = 1
        return opas
    
    # Change the symbol in that many frames
    symShowFrames = 11*frameConst
    waitNextPairFrames = 54*frameConst # waitNextPairFrames = 54*frameConst # (aprox 900 ms, 905 in original)
    
    # Load the table using PsychoPy's built-in function
    task_data = data.importConditions(instrFile)
    #print(task_data)
    # Initialize the dictionary
    task_texts = {}
    
    # Populate the dictionary from the loaded table
    for row in task_data:
        key = row['key'].strip()
        message = row['translated_message'].strip()
        task_texts[key] = message
    
    # For specific use (e.g., hands in translation)
    hands = ['left', 'right']
    hands_in_translation = [task_texts['left_translation'], task_texts['right_translation']]
    feedback_snd_translation = [task_texts['feedback_on_text'], task_texts['feedback_off_text']]
    pair_snd_translation = [task_texts['pairs_sound_on_text'], task_texts['pairs_sound_off_text']]
    
    slow_text_in_translation = task_texts['slow_text']
    
    # Example: Counting keys starting with 'general_intro'
    partial_key = 'general_intro'
    # Initialize count
    count = 0
    
    # Iterate through the keys and count matches
    for key in task_texts.keys():
        if key.startswith(partial_key):
            count += 1
    
    if int(expInfo['testRun']):
        presentInstructionsFor = 0.5
    else:
        presentInstructionsFor = 1e6  # Effectively "infinite" 
    
    vol = float(expInfo['volume'])
    trainingSession = expInfo['trainingSession']
    eyeTrackerOn = expInfo['eyeTracker']
    
    if trainingSession:
    #    blockRowIndx = range(0,1)
        repeatBlockN = 1 
    else:
        repeatBlockN = 2
    #    blockRowIndx = ''
    intro_text = visual.TextStim(win=win, name='intro_text',
        text='',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=32.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    intro_key = keyboard.Keyboard(deviceName='defaultKeyboard')
    etRecord_intro = EyetrackerControl(
        tracker=eyetracker,
        actionType='Start Only'
    )
    light_trig_test = visual.Rect(
        win=win, name='light_trig_test',units='norm', 
        width=(0.1, 0.1)[0], height=(0.1, 0.1)[1],
        ori=0.0, pos=(-0.875, -1), draggable=False, anchor='center',
        lineWidth=1.0,
        colorSpace='rgb', lineColor='white', fillColor='white',
        opacity=None, depth=-4.0, interpolate=True)
    
    # --- Initialize components for Routine "calib_instr" ---
    calib_instr_on_screen = visual.TextStim(win=win, name='calib_instr_on_screen',
        text='',
        font='Arial',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=30.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    calib_instr_key = keyboard.Keyboard(deviceName='defaultKeyboard')
    etRecord = EyetrackerControl(
        tracker=eyetracker,
        actionType='Start Only'
    )
    
    # --- Initialize components for Routine "block_intro" ---
    # Run 'Begin Experiment' code from block_code
    repeatCondN = 1
    
    block_text = visual.TextStim(win=win, name='block_text',
        text='',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=30.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    block_key_resp = keyboard.Keyboard(deviceName='defaultKeyboard')
    
    # --- Initialize components for Routine "cond_setup" ---
    # Run 'Begin Experiment' code from cond_setup_code
    eog_calib = expInfo['eogCalib']
    
    def make_positions(layout):
        if layout == "x":
            return [(float(x), 0.0) for x in x_points]
        elif layout == "grid":
            xs = np.linspace(-x_max, x_max, nx)
            ys = np.linspace(-y_max, y_max, ny)
            pos = [(float(x), float(y)) for y in ys[::-1] for x in xs]
            return pos
        else:
            raise ValueError("Unknown layout: " + str(layout))
    light_dur = 0
    calib_dot = visual.ShapeStim(
        win=win, name='calib_dot',units='deg', 
        size=(0.5, 0.5), vertices='circle',
        ori=0.0, pos=(0, 0), draggable=False, anchor='center',
        lineWidth=2.0,
        colorSpace='rgb', lineColor='blue', fillColor='red',
        opacity=None, depth=-1.0, interpolate=True)
    calib_text_on_screen = visual.TextStim(win=win, name='calib_text_on_screen',
        text='',
        font='Arial',
        pos=(0, 2.5), draggable=False, height=1.0, wrapWidth=None, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-2.0);
    light_trig_eog = visual.Rect(
        win=win, name='light_trig_eog',units='norm', 
        width=(0.1, 0.1)[0], height=(0.1, 0.1)[1],
        ori=0.0, pos=(-0.875, -1), draggable=False, anchor='center',
        lineWidth=1.0,
        colorSpace='rgb', lineColor='white', fillColor='white',
        opacity=None, depth=-3.0, interpolate=True)
    
    # --- Initialize components for Routine "cond_intro" ---
    # Run 'Begin Experiment' code from hands
    import math # for ceil
    text_block_above = visual.TextStim(win=win, name='text_block_above',
        text='',
        font='Open Sans',
        pos=(0, 5), draggable=False, height=2.0, wrapWidth=30.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    key_block_intro = keyboard.Keyboard(deviceName='defaultKeyboard')
    text_block_below = visual.TextStim(win=win, name='text_block_below',
        text='',
        font='Open Sans',
        pos=(0, -6), draggable=False, height=1.0, wrapWidth=30.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-3.0);
    please_fixate = visual.TextStim(win=win, name='please_fixate',
        text='',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=0.45, wrapWidth=6.0, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-4.0);
    
    # --- Initialize components for Routine "iti" ---
    # Run 'Begin Experiment' code from iti_code
    absNumOfTrials = 0 # Keeps track of the number of trials 
    fix_iti = visual.TextStim(win=win, name='fix_iti',
        text='+',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=None, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    
    # --- Initialize components for Routine "trial" ---
    fix_trial = visual.TextStim(win=win, name='fix_trial',
        text='+',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=None, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=-1.0);
    roi = visual.ROI(win, name='roi', device=eyetracker,
        debug=False,
        shape='circle',
        pos=(0, 0), size=(2, 2), 
        anchor='center', ori=0.0, depth=-2
        )
    light_trig = visual.Rect(
        win=win, name='light_trig',units='norm', 
        width=(0.1, 0.1)[0], height=(0.1, 0.1)[1],
        ori=0.0, pos=(-0.875, -1), draggable=False, anchor='center',
        lineWidth=1.0,
        colorSpace='rgb', lineColor='white', fillColor='white',
        opacity=None, depth=-3.0, interpolate=True)
    
    # --- Initialize components for Routine "outro" ---
    outro_text = visual.TextStim(win=win, name='outro_text',
        text='',
        font='Open Sans',
        pos=(0, 0), draggable=False, height=1.0, wrapWidth=None, ori=0.0, 
        color='white', colorSpace='rgb', opacity=None, 
        languageStyle='LTR',
        depth=0.0);
    
    # create some handy timers
    
    # global clock to track the time since experiment started
    if globalClock is None:
        # create a clock if not given one
        globalClock = core.Clock()
    if isinstance(globalClock, str):
        # if given a string, make a clock accoridng to it
        if globalClock == 'float':
            # get timestamps as a simple value
            globalClock = core.Clock(format='float')
        elif globalClock == 'iso':
            # get timestamps in ISO format
            globalClock = core.Clock(format='%Y-%m-%d_%H:%M:%S.%f%z')
        else:
            # get timestamps in a custom format
            globalClock = core.Clock(format=globalClock)
    if ioServer is not None:
        ioServer.syncClock(globalClock)
    logging.setDefaultClock(globalClock)
    if eyetracker is not None:
        eyetracker.enableEventReporting()
    # routine timer to track time remaining of each (possibly non-slip) routine
    routineTimer = core.Clock()
    win.flip()  # flip window to reset last flip timer
    # store the exact time the global clock started
    expInfo['expStart'] = data.getDateStr(
        format='%Y-%m-%d %Hh%M.%S.%f %z', fractionalSecondDigits=6
    )
    
    # set up handler to look after randomisation of conditions etc
    intro = data.TrialHandler2(
        name='intro',
        nReps=1.0, 
        method='sequential', 
        extraInfo=expInfo, 
        originPath=-1, 
        trialList=data.importConditions(
        instrFile, 
        selection=range(0,count)
    )
    , 
        seed=None, 
        isTrials=False, 
    )
    thisExp.addLoop(intro)  # add the loop to the experiment
    thisIntro = intro.trialList[0]  # so we can initialise stimuli with some values
    # abbreviate parameter names if possible (e.g. rgb = thisIntro.rgb)
    if thisIntro != None:
        for paramName in thisIntro:
            globals()[paramName] = thisIntro[paramName]
    
    for thisIntro in intro:
        intro.status = STARTED
        if hasattr(thisIntro, 'status'):
            thisIntro.status = STARTED
        currentLoop = intro
        thisExp.timestampOnFlip(win, 'thisRow.t', format=globalClock.format)
        # abbreviate parameter names if possible (e.g. rgb = thisIntro.rgb)
        if thisIntro != None:
            for paramName in thisIntro:
                globals()[paramName] = thisIntro[paramName]
        
        # --- Prepare to start Routine "setup" ---
        # create an object to store info about Routine setup
        setup = data.Routine(
            name='setup',
            components=[intro_text, intro_key, etRecord_intro, light_trig_test],
        )
        setup.status = NOT_STARTED
        continueRoutine = True
        # update component parameters for each repeat
        intro_text.setText(translated_message)
        # create starting attributes for intro_key
        intro_key.keys = []
        intro_key.rt = []
        _intro_key_allKeys = []
        # store start times for setup
        setup.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
        setup.tStart = globalClock.getTime(format='float')
        setup.status = STARTED
        thisExp.addData('setup.started', setup.tStart)
        setup.maxDuration = None
        # keep track of which components have finished
        setupComponents = setup.components
        for thisComponent in setup.components:
            thisComponent.tStart = None
            thisComponent.tStop = None
            thisComponent.tStartRefresh = None
            thisComponent.tStopRefresh = None
            if hasattr(thisComponent, 'status'):
                thisComponent.status = NOT_STARTED
        # reset timers
        t = 0
        _timeToFirstFrame = win.getFutureFlipTime(clock="now")
        frameN = -1
        
        # --- Run Routine "setup" ---
        thisExp.currentRoutine = setup
        setup.forceEnded = routineForceEnded = not continueRoutine
        while continueRoutine:
            # if trial has changed, end Routine now
            if hasattr(thisIntro, 'status') and thisIntro.status == STOPPING:
                continueRoutine = False
            # get current time
            t = routineTimer.getTime()
            tThisFlip = win.getFutureFlipTime(clock=routineTimer)
            tThisFlipGlobal = win.getFutureFlipTime(clock=None)
            frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
            # update/draw components on each frame
            
            # *intro_text* updates
            
            # if intro_text is starting this frame...
            if intro_text.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                intro_text.frameNStart = frameN  # exact frame index
                intro_text.tStart = t  # local t and not account for scr refresh
                intro_text.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(intro_text, 'tStartRefresh')  # time at next scr refresh
                # update status
                intro_text.status = STARTED
                intro_text.setAutoDraw(True)
            
            # if intro_text is active this frame...
            if intro_text.status == STARTED:
                # update params
                pass
            
            # *intro_key* updates
            waitOnFlip = False
            
            # if intro_key is starting this frame...
            if intro_key.status == NOT_STARTED and tThisFlip >= 1-frameTolerance:
                # keep track of start time/frame for later
                intro_key.frameNStart = frameN  # exact frame index
                intro_key.tStart = t  # local t and not account for scr refresh
                intro_key.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(intro_key, 'tStartRefresh')  # time at next scr refresh
                # update status
                intro_key.status = STARTED
                # keyboard checking is just starting
                waitOnFlip = True
                win.callOnFlip(intro_key.clock.reset)  # t=0 on next screen flip
                win.callOnFlip(intro_key.clearEvents, eventType='keyboard')  # clear events on next screen flip
            if intro_key.status == STARTED and not waitOnFlip:
                theseKeys = intro_key.getKeys(keyList=['space'], ignoreKeys=["escape"], waitRelease=False)
                _intro_key_allKeys.extend(theseKeys)
                if len(_intro_key_allKeys):
                    intro_key.keys = _intro_key_allKeys[-1].name  # just the last key pressed
                    intro_key.rt = _intro_key_allKeys[-1].rt
                    intro_key.duration = _intro_key_allKeys[-1].duration
                    # a response ends the routine
                    continueRoutine = False
            
            # *etRecord_intro* updates
            
            # if etRecord_intro is starting this frame...
            if etRecord_intro.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                etRecord_intro.frameNStart = frameN  # exact frame index
                etRecord_intro.tStart = t  # local t and not account for scr refresh
                etRecord_intro.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(etRecord_intro, 'tStartRefresh')  # time at next scr refresh
                # add timestamp to datafile
                thisExp.timestampOnFlip(win, 'etRecord_intro.started')
                # update status
                etRecord_intro.status = STARTED
                etRecord_intro.start()
            if etRecord_intro.status == STARTED:
                etRecord_intro.tStop = t  # not accounting for scr refresh
                etRecord_intro.tStopRefresh = tThisFlipGlobal  # on global time
                etRecord_intro.frameNStop = frameN  # exact frame index
                etRecord_intro.status = FINISHED
            
            # *light_trig_test* updates
            
            # if light_trig_test is starting this frame...
            if light_trig_test.status == NOT_STARTED and expInfo['lightTrig'] and (intro.thisN > 0):
                # keep track of start time/frame for later
                light_trig_test.frameNStart = frameN  # exact frame index
                light_trig_test.tStart = t  # local t and not account for scr refresh
                light_trig_test.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(light_trig_test, 'tStartRefresh')  # time at next scr refresh
                # add timestamp to datafile
                thisExp.timestampOnFlip(win, 'light_trig_test.started')
                # update status
                light_trig_test.status = STARTED
                light_trig_test.setAutoDraw(True)
            
            # if light_trig_test is active this frame...
            if light_trig_test.status == STARTED:
                # update params
                pass
            
            # if light_trig_test is stopping this frame...
            if light_trig_test.status == STARTED:
                if frameN >= (light_trig_test.frameNStart + 102):
                    # keep track of stop time/frame for later
                    light_trig_test.tStop = t  # not accounting for scr refresh
                    light_trig_test.tStopRefresh = tThisFlipGlobal  # on global time
                    light_trig_test.frameNStop = frameN  # exact frame index
                    # add timestamp to datafile
                    thisExp.timestampOnFlip(win, 'light_trig_test.stopped')
                    # update status
                    light_trig_test.status = FINISHED
                    light_trig_test.setAutoDraw(False)
            
            # check for quit (typically the Esc key)
            if defaultKeyboard.getKeys(keyList=["escape"]):
                thisExp.status = FINISHED
            if thisExp.status == FINISHED or endExpNow:
                endExperiment(thisExp, win=win)
                return
            # pause experiment here if requested
            if thisExp.status == PAUSED:
                pauseExperiment(
                    thisExp=thisExp, 
                    win=win, 
                    timers=[routineTimer, globalClock], 
                    currentRoutine=setup,
                )
                # skip the frame we paused on
                continue
            
            # has a Component requested the Routine to end?
            if not continueRoutine:
                setup.forceEnded = routineForceEnded = True
            # has the Routine been forcibly ended?
            if setup.forceEnded or routineForceEnded:
                break
            # has every Component finished?
            continueRoutine = False
            for thisComponent in setup.components:
                if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                    continueRoutine = True
                    break  # at least one component has not yet finished
            
            # refresh the screen
            if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                win.flip()
        
        # --- Ending Routine "setup" ---
        for thisComponent in setup.components:
            if hasattr(thisComponent, "setAutoDraw"):
                thisComponent.setAutoDraw(False)
        # store stop times for setup
        setup.tStop = globalClock.getTime(format='float')
        setup.tStopRefresh = tThisFlipGlobal
        thisExp.addData('setup.stopped', setup.tStop)
        # Run 'End Routine' code from define_vars
        thisExp.addData('translated_message',expInfo['translation'].lower()+'.xlsx')
        # check responses
        if intro_key.keys in ['', [], None]:  # No response was made
            intro_key.keys = None
        intro.addData('intro_key.keys',intro_key.keys)
        if intro_key.keys != None:  # we had a response
            intro.addData('intro_key.rt', intro_key.rt)
            intro.addData('intro_key.duration', intro_key.duration)
        # the Routine "setup" was not non-slip safe, so reset the non-slip timer
        routineTimer.reset()
        # mark thisIntro as finished
        if hasattr(thisIntro, 'status'):
            thisIntro.status = FINISHED
        # if awaiting a pause, pause now
        if intro.status == PAUSED:
            thisExp.status = PAUSED
            pauseExperiment(
                thisExp=thisExp, 
                win=win, 
                timers=[globalClock], 
            )
            # once done pausing, restore running status
            intro.status = STARTED
    # completed 1.0 repeats of 'intro'
    intro.status = FINISHED
    
    
    # set up handler to look after randomisation of conditions etc
    eyeTracker = data.TrialHandler2(
        name='eyeTracker',
        nReps=eyeTrackerOn, 
        method='random', 
        extraInfo=expInfo, 
        originPath=-1, 
        trialList=[None], 
        seed=None, 
        isTrials=False, 
    )
    thisExp.addLoop(eyeTracker)  # add the loop to the experiment
    thisEyeTracker = eyeTracker.trialList[0]  # so we can initialise stimuli with some values
    # abbreviate parameter names if possible (e.g. rgb = thisEyeTracker.rgb)
    if thisEyeTracker != None:
        for paramName in thisEyeTracker:
            globals()[paramName] = thisEyeTracker[paramName]
    
    for thisEyeTracker in eyeTracker:
        eyeTracker.status = STARTED
        if hasattr(thisEyeTracker, 'status'):
            thisEyeTracker.status = STARTED
        currentLoop = eyeTracker
        thisExp.timestampOnFlip(win, 'thisRow.t', format=globalClock.format)
        # abbreviate parameter names if possible (e.g. rgb = thisEyeTracker.rgb)
        if thisEyeTracker != None:
            for paramName in thisEyeTracker:
                globals()[paramName] = thisEyeTracker[paramName]
        
        # --- Prepare to start Routine "calib_instr" ---
        # create an object to store info about Routine calib_instr
        calib_instr = data.Routine(
            name='calib_instr',
            components=[calib_instr_on_screen, calib_instr_key, etRecord],
        )
        calib_instr.status = NOT_STARTED
        continueRoutine = True
        # update component parameters for each repeat
        # Run 'Begin Routine' code from tracker_reminder
        print(
            "Reminder: If you are using an eye tracker, enable HDF5 data saving in "
            "Settings (cogwheel icon > Data > Save hdf5 file)."
        )
        calib_instr_on_screen.setText(task_texts['bText_training'])
        # create starting attributes for calib_instr_key
        calib_instr_key.keys = []
        calib_instr_key.rt = []
        _calib_instr_key_allKeys = []
        # store start times for calib_instr
        calib_instr.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
        calib_instr.tStart = globalClock.getTime(format='float')
        calib_instr.status = STARTED
        thisExp.addData('calib_instr.started', calib_instr.tStart)
        calib_instr.maxDuration = None
        # keep track of which components have finished
        calib_instrComponents = calib_instr.components
        for thisComponent in calib_instr.components:
            thisComponent.tStart = None
            thisComponent.tStop = None
            thisComponent.tStartRefresh = None
            thisComponent.tStopRefresh = None
            if hasattr(thisComponent, 'status'):
                thisComponent.status = NOT_STARTED
        # reset timers
        t = 0
        _timeToFirstFrame = win.getFutureFlipTime(clock="now")
        frameN = -1
        
        # --- Run Routine "calib_instr" ---
        thisExp.currentRoutine = calib_instr
        calib_instr.forceEnded = routineForceEnded = not continueRoutine
        while continueRoutine:
            # if trial has changed, end Routine now
            if hasattr(thisEyeTracker, 'status') and thisEyeTracker.status == STOPPING:
                continueRoutine = False
            # get current time
            t = routineTimer.getTime()
            tThisFlip = win.getFutureFlipTime(clock=routineTimer)
            tThisFlipGlobal = win.getFutureFlipTime(clock=None)
            frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
            # update/draw components on each frame
            
            # *calib_instr_on_screen* updates
            
            # if calib_instr_on_screen is starting this frame...
            if calib_instr_on_screen.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                calib_instr_on_screen.frameNStart = frameN  # exact frame index
                calib_instr_on_screen.tStart = t  # local t and not account for scr refresh
                calib_instr_on_screen.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(calib_instr_on_screen, 'tStartRefresh')  # time at next scr refresh
                # add timestamp to datafile
                thisExp.timestampOnFlip(win, 'calib_instr_on_screen.started')
                # update status
                calib_instr_on_screen.status = STARTED
                calib_instr_on_screen.setAutoDraw(True)
            
            # if calib_instr_on_screen is active this frame...
            if calib_instr_on_screen.status == STARTED:
                # update params
                pass
            
            # *calib_instr_key* updates
            waitOnFlip = False
            
            # if calib_instr_key is starting this frame...
            if calib_instr_key.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                calib_instr_key.frameNStart = frameN  # exact frame index
                calib_instr_key.tStart = t  # local t and not account for scr refresh
                calib_instr_key.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(calib_instr_key, 'tStartRefresh')  # time at next scr refresh
                # update status
                calib_instr_key.status = STARTED
                # keyboard checking is just starting
                waitOnFlip = True
                win.callOnFlip(calib_instr_key.clock.reset)  # t=0 on next screen flip
                win.callOnFlip(calib_instr_key.clearEvents, eventType='keyboard')  # clear events on next screen flip
            if calib_instr_key.status == STARTED and not waitOnFlip:
                theseKeys = calib_instr_key.getKeys(keyList=['space'], ignoreKeys=["escape"], waitRelease=False)
                _calib_instr_key_allKeys.extend(theseKeys)
                if len(_calib_instr_key_allKeys):
                    calib_instr_key.keys = _calib_instr_key_allKeys[-1].name  # just the last key pressed
                    calib_instr_key.rt = _calib_instr_key_allKeys[-1].rt
                    calib_instr_key.duration = _calib_instr_key_allKeys[-1].duration
                    # a response ends the routine
                    continueRoutine = False
            
            # *etRecord* updates
            
            # if etRecord is starting this frame...
            if etRecord.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                etRecord.frameNStart = frameN  # exact frame index
                etRecord.tStart = t  # local t and not account for scr refresh
                etRecord.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(etRecord, 'tStartRefresh')  # time at next scr refresh
                # add timestamp to datafile
                thisExp.timestampOnFlip(win, 'etRecord.started')
                # update status
                etRecord.status = STARTED
                etRecord.start()
            if etRecord.status == STARTED:
                etRecord.tStop = t  # not accounting for scr refresh
                etRecord.tStopRefresh = tThisFlipGlobal  # on global time
                etRecord.frameNStop = frameN  # exact frame index
                etRecord.status = FINISHED
            
            # check for quit (typically the Esc key)
            if defaultKeyboard.getKeys(keyList=["escape"]):
                thisExp.status = FINISHED
            if thisExp.status == FINISHED or endExpNow:
                endExperiment(thisExp, win=win)
                return
            # pause experiment here if requested
            if thisExp.status == PAUSED:
                pauseExperiment(
                    thisExp=thisExp, 
                    win=win, 
                    timers=[routineTimer, globalClock], 
                    currentRoutine=calib_instr,
                )
                # skip the frame we paused on
                continue
            
            # has a Component requested the Routine to end?
            if not continueRoutine:
                calib_instr.forceEnded = routineForceEnded = True
            # has the Routine been forcibly ended?
            if calib_instr.forceEnded or routineForceEnded:
                break
            # has every Component finished?
            continueRoutine = False
            for thisComponent in calib_instr.components:
                if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                    continueRoutine = True
                    break  # at least one component has not yet finished
            
            # refresh the screen
            if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                win.flip()
        
        # --- Ending Routine "calib_instr" ---
        for thisComponent in calib_instr.components:
            if hasattr(thisComponent, "setAutoDraw"):
                thisComponent.setAutoDraw(False)
        # store stop times for calib_instr
        calib_instr.tStop = globalClock.getTime(format='float')
        calib_instr.tStopRefresh = tThisFlipGlobal
        thisExp.addData('calib_instr.stopped', calib_instr.tStop)
        # Run 'End Routine' code from tracker_reminder
        # calib_instr_on_screen.opacity = 0
        # check responses
        if calib_instr_key.keys in ['', [], None]:  # No response was made
            calib_instr_key.keys = None
        eyeTracker.addData('calib_instr_key.keys',calib_instr_key.keys)
        if calib_instr_key.keys != None:  # we had a response
            eyeTracker.addData('calib_instr_key.rt', calib_instr_key.rt)
            eyeTracker.addData('calib_instr_key.duration', calib_instr_key.duration)
        # the Routine "calib_instr" was not non-slip safe, so reset the non-slip timer
        routineTimer.reset()
        # define target for calibration
        calibrationTarget = visual.TargetStim(win, 
            name='calibrationTarget',
            radius=0.25, 
            fillColor='', 
            borderColor='white', 
            lineWidth=2.0, 
            innerRadius=0.1, 
            innerFillColor='green', 
            innerBorderColor='white', 
            innerLineWidth=2.0,
            colorSpace='rgb', 
            units=None
        )
        # define parameters for calibration
        calibration = EyetrackerCalibration(win, 
            eyetracker, calibrationTarget,
            units=None, colorSpace='rgb',
            progressMode='time', targetDur=1.5, expandScale=1.5,
            targetLayout='NINE_POINTS', randomisePos=True, textColor='white',
            movementAnimation=True, targetDelay=1.0
        )
        # run calibration
        calibration.run()
        # clear any keypresses from during calibration so they don't interfere with the experiment
        defaultKeyboard.clearEvents()
        # the Routine "calibration" was not non-slip safe, so reset the non-slip timer
        routineTimer.reset()
        # define target for validation
        validationTarget = visual.TargetStim(win, 
            name='validationTarget',
            radius=0.25, fillColor='', borderColor='white', lineWidth=2.0,
            innerRadius=0.1, innerFillColor='green', innerBorderColor='white', innerLineWidth=2.0,
            colorSpace='rgb', units=None
        )
        # define parameters for validation
        validation = iohub.ValidationProcedure(win,
            target=validationTarget,
            gaze_cursor='green', 
            positions='NINE_POINTS', randomize_positions=True,
            expand_scale=1.5, target_duration=1.5,
            enable_position_animation=True, target_delay=1.0,
            progress_on_key=None, text_color='auto',
            show_results_screen=True, save_results_screen=False,
            color_space='rgb', unit_type=None
        )
        # run validation
        validation.run()
        # clear any keypresses from during validation so they don't interfere with the experiment
        defaultKeyboard.clearEvents()
        # the Routine "validation" was not non-slip safe, so reset the non-slip timer
        routineTimer.reset()
        # mark thisEyeTracker as finished
        if hasattr(thisEyeTracker, 'status'):
            thisEyeTracker.status = FINISHED
        # if awaiting a pause, pause now
        if eyeTracker.status == PAUSED:
            thisExp.status = PAUSED
            pauseExperiment(
                thisExp=thisExp, 
                win=win, 
                timers=[globalClock], 
            )
            # once done pausing, restore running status
            eyeTracker.status = STARTED
    # completed eyeTrackerOn repeats of 'eyeTracker'
    eyeTracker.status = FINISHED
    
    
    # set up handler to look after randomisation of conditions etc
    blocks = data.TrialHandler2(
        name='blocks',
        nReps=repeatBlockN, 
        method='sequential', 
        extraInfo=expInfo, 
        originPath=-1, 
        trialList=[None], 
        seed=None, 
        isTrials=False, 
    )
    thisExp.addLoop(blocks)  # add the loop to the experiment
    thisBlock = blocks.trialList[0]  # so we can initialise stimuli with some values
    # abbreviate parameter names if possible (e.g. rgb = thisBlock.rgb)
    if thisBlock != None:
        for paramName in thisBlock:
            globals()[paramName] = thisBlock[paramName]
    
    for thisBlock in blocks:
        blocks.status = STARTED
        if hasattr(thisBlock, 'status'):
            thisBlock.status = STARTED
        currentLoop = blocks
        thisExp.timestampOnFlip(win, 'thisRow.t', format=globalClock.format)
        # abbreviate parameter names if possible (e.g. rgb = thisBlock.rgb)
        if thisBlock != None:
            for paramName in thisBlock:
                globals()[paramName] = thisBlock[paramName]
        
        # --- Prepare to start Routine "block_intro" ---
        # create an object to store info about Routine block_intro
        block_intro = data.Routine(
            name='block_intro',
            components=[block_text, block_key_resp],
        )
        block_intro.status = NOT_STARTED
        continueRoutine = True
        # update component parameters for each repeat
        # Run 'Begin Routine' code from block_code
        if blocks.thisN > 0:
            isTraining = 0
        else:
            isTraining = 1
        
        if not isTraining or trainingSession:
            repeatCondN = 3
        else:
            repeatCondN = 1
        
        if isTraining:
            if (eyeTrackerOn and eog_calib) or (not eyeTrackerOn and not eog_calib) or (eyeTrackerOn and not eog_calib):
                bText = ''
                continueRoutine = False
            else:
                bText = task_texts['bText_training'] # 'Following are the training trials \n\n Press "space" to begin...'        
        else:
            bText = task_texts['bText_experiment'] # 'Following are the experimental trials \n\n Press "space" to begin...'
        
        block_text.setText(bText)
        # create starting attributes for block_key_resp
        block_key_resp.keys = []
        block_key_resp.rt = []
        _block_key_resp_allKeys = []
        # store start times for block_intro
        block_intro.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
        block_intro.tStart = globalClock.getTime(format='float')
        block_intro.status = STARTED
        block_intro.maxDuration = presentInstructionsFor
        # keep track of which components have finished
        block_introComponents = block_intro.components
        for thisComponent in block_intro.components:
            thisComponent.tStart = None
            thisComponent.tStop = None
            thisComponent.tStartRefresh = None
            thisComponent.tStopRefresh = None
            if hasattr(thisComponent, 'status'):
                thisComponent.status = NOT_STARTED
        # reset timers
        t = 0
        _timeToFirstFrame = win.getFutureFlipTime(clock="now")
        frameN = -1
        
        # --- Run Routine "block_intro" ---
        thisExp.currentRoutine = block_intro
        block_intro.forceEnded = routineForceEnded = not continueRoutine
        while continueRoutine:
            # if trial has changed, end Routine now
            if hasattr(thisBlock, 'status') and thisBlock.status == STOPPING:
                continueRoutine = False
            # get current time
            t = routineTimer.getTime()
            tThisFlip = win.getFutureFlipTime(clock=routineTimer)
            tThisFlipGlobal = win.getFutureFlipTime(clock=None)
            frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
            # update/draw components on each frame
            # is it time to end the Routine? (based on local clock)
            if tThisFlip > block_intro.maxDuration-frameTolerance:
                block_intro.maxDurationReached = True
                continueRoutine = False
            
            # *block_text* updates
            
            # if block_text is starting this frame...
            if block_text.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                block_text.frameNStart = frameN  # exact frame index
                block_text.tStart = t  # local t and not account for scr refresh
                block_text.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(block_text, 'tStartRefresh')  # time at next scr refresh
                # update status
                block_text.status = STARTED
                block_text.setAutoDraw(True)
            
            # if block_text is active this frame...
            if block_text.status == STARTED:
                # update params
                pass
            
            # *block_key_resp* updates
            waitOnFlip = False
            
            # if block_key_resp is starting this frame...
            if block_key_resp.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                # keep track of start time/frame for later
                block_key_resp.frameNStart = frameN  # exact frame index
                block_key_resp.tStart = t  # local t and not account for scr refresh
                block_key_resp.tStartRefresh = tThisFlipGlobal  # on global time
                win.timeOnFlip(block_key_resp, 'tStartRefresh')  # time at next scr refresh
                # update status
                block_key_resp.status = STARTED
                # keyboard checking is just starting
                waitOnFlip = True
                win.callOnFlip(block_key_resp.clock.reset)  # t=0 on next screen flip
                win.callOnFlip(block_key_resp.clearEvents, eventType='keyboard')  # clear events on next screen flip
            if block_key_resp.status == STARTED and not waitOnFlip:
                theseKeys = block_key_resp.getKeys(keyList=['space'], ignoreKeys=["escape"], waitRelease=False)
                _block_key_resp_allKeys.extend(theseKeys)
                if len(_block_key_resp_allKeys):
                    block_key_resp.keys = _block_key_resp_allKeys[-1].name  # just the last key pressed
                    block_key_resp.rt = _block_key_resp_allKeys[-1].rt
                    block_key_resp.duration = _block_key_resp_allKeys[-1].duration
                    # a response ends the routine
                    continueRoutine = False
            
            # check for quit (typically the Esc key)
            if defaultKeyboard.getKeys(keyList=["escape"]):
                thisExp.status = FINISHED
            if thisExp.status == FINISHED or endExpNow:
                endExperiment(thisExp, win=win)
                return
            # pause experiment here if requested
            if thisExp.status == PAUSED:
                pauseExperiment(
                    thisExp=thisExp, 
                    win=win, 
                    timers=[routineTimer, globalClock], 
                    currentRoutine=block_intro,
                )
                # skip the frame we paused on
                continue
            
            # has a Component requested the Routine to end?
            if not continueRoutine:
                block_intro.forceEnded = routineForceEnded = True
            # has the Routine been forcibly ended?
            if block_intro.forceEnded or routineForceEnded:
                break
            # has every Component finished?
            continueRoutine = False
            for thisComponent in block_intro.components:
                if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                    continueRoutine = True
                    break  # at least one component has not yet finished
            
            # refresh the screen
            if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                win.flip()
        
        # --- Ending Routine "block_intro" ---
        for thisComponent in block_intro.components:
            if hasattr(thisComponent, "setAutoDraw"):
                thisComponent.setAutoDraw(False)
        # store stop times for block_intro
        block_intro.tStop = globalClock.getTime(format='float')
        block_intro.tStopRefresh = tThisFlipGlobal
        # check responses
        if block_key_resp.keys in ['', [], None]:  # No response was made
            block_key_resp.keys = None
        blocks.addData('block_key_resp.keys',block_key_resp.keys)
        if block_key_resp.keys != None:  # we had a response
            blocks.addData('block_key_resp.rt', block_key_resp.rt)
            blocks.addData('block_key_resp.duration', block_key_resp.duration)
        # the Routine "block_intro" was not non-slip safe, so reset the non-slip timer
        routineTimer.reset()
        
        # set up handler to look after randomisation of conditions etc
        conditions = data.TrialHandler2(
            name='conditions',
            nReps=repeatCondN, 
            method='random', 
            extraInfo=expInfo, 
            originPath=-1, 
            trialList=data.importConditions('conditions.xlsx'), 
            seed=None, 
            isTrials=True, 
        )
        thisExp.addLoop(conditions)  # add the loop to the experiment
        thisCondition = conditions.trialList[0]  # so we can initialise stimuli with some values
        # abbreviate parameter names if possible (e.g. rgb = thisCondition.rgb)
        if thisCondition != None:
            for paramName in thisCondition:
                globals()[paramName] = thisCondition[paramName]
        if thisSession is not None:
            # if running in a Session with a Liaison client, send data up to now
            thisSession.sendExperimentData()
        
        for thisCondition in conditions:
            conditions.status = STARTED
            if hasattr(thisCondition, 'status'):
                thisCondition.status = STARTED
            currentLoop = conditions
            thisExp.timestampOnFlip(win, 'thisRow.t', format=globalClock.format)
            if thisSession is not None:
                # if running in a Session with a Liaison client, send data up to now
                thisSession.sendExperimentData()
            # abbreviate parameter names if possible (e.g. rgb = thisCondition.rgb)
            if thisCondition != None:
                for paramName in thisCondition:
                    globals()[paramName] = thisCondition[paramName]
            
            # --- Prepare to start Routine "cond_setup" ---
            # create an object to store info about Routine cond_setup
            cond_setup = data.Routine(
                name='cond_setup',
                components=[calib_dot, calib_text_on_screen, light_trig_eog],
            )
            cond_setup.status = NOT_STARTED
            continueRoutine = True
            # update component parameters for each repeat
            # Run 'Begin Routine' code from cond_setup_code
            if isTraining and not trainingSession:
                nTrials = 10 # trials per each row in the condition table
            else:
                nTrials = 40
            
            from itertools import combinations
            
            pairPercent = 75  # Set to 75 for the alternative allocation.
            nSymbolSteps = 17
            minPairGap = 6   # In symbol updates, including in the slow trials.
            
            if pairPercent not in (70, 75):
                raise ValueError("Choose 70 or 75 for pairPercent")
            
            if nTrials == 40:
                if pairPercent == 70:
                    halfCounts = [0]*6 + [1]*6 + [2]*4 + [3]*4
                else:
                    halfCounts = [0]*5 + [1]*7 + [2]*5 + [3]*3
                firstHalf = halfCounts.copy()
                secondHalf = halfCounts.copy()
                shuffle(firstHalf)
                shuffle(secondHalf)
                pairCounts = firstHalf + secondHalf
            elif nTrials == 10:
                # Short practice. For 75%, alternate 7 and 8 across blocks.
                if pairPercent == 75 and conditions.thisN % 2:
                    pairCounts = [0]*2 + [1]*4 + [2]*3 + [3]
                else:
                    pairCounts = [0]*3 + [1]*3 + [2]*2 + [3]*2
                shuffle(pairCounts)
            else:
                raise ValueError("Pair schedule expects 10 or 40 trials per block")
            
            # Each tuple gives the zero-based updates that should contain a pair.
            # combinations(..., 0) supplies the empty tuple for a catch trial.
            pairOptions = {}
            for pairK in range(4):
                pairOptions[pairK] = [
                    steps for steps in combinations(range(1, nSymbolSteps), pairK)
                    if all(y - x >= minPairGap for x, y in zip(steps, steps[1:]))
                ]
            pairPlan = [
                pairOptions[k][randint(0, len(pairOptions[k]))] for k in pairCounts
            ]
            
            attendedCols = (int(pos2attLeft) - 1, int(pos2attRight) - 1)
            if len(set(attendedCols)) != 2 or not all(0 <= col < 4 for col in attendedCols):
                raise ValueError("Check the two attended positions in conditions.xlsx")
            otherCols = [col for col in range(4) if col not in attendedCols]
            groupSize = 20 if nTrials == 40 else 10
            symbolPlan = []
            
            for groupStart in range(0, nTrials, groupSize):
                groupSteps = pairPlan[groupStart:groupStart + groupSize]
                nRows = groupSize * nSymbolSteps
                pairRows = [
                    ti * nSymbolSteps + si
                    for ti, steps in enumerate(groupSteps) for si in steps
                ]
            
                # Mark all scheduled pairs in both attended columns.
                showEight = np.zeros((nRows, 4), dtype=bool)
                for col in attendedCols:
                    showEight[pairRows, col] = True
            
                # Disjoint sets of single 8s cannot create additional attended pairs.
                freeRows = np.flatnonzero(~showEight[:, attendedCols[0]])
                shuffle(freeRows)
                nSingleSide = 6 * groupSize
                if 2 * nSingleSide > len(freeRows):
                    raise ValueError("Too few updates available for single targets")
                showEight[freeRows[:nSingleSide], attendedCols[0]] = True
                showEight[freeRows[nSingleSide:2*nSingleSide], attendedCols[1]] = True
            
                # Give each unattended position the same total at random updates.
                nPerPosition = len(pairRows) + nSingleSide
                for col in otherCols:
                    chosenRows = np.random.choice(nRows, nPerPosition, replace=False)
                    showEight[chosenRows, col] = True
            
                # Select distinct non-targets within each display, then insert the 8s.
                codes = np.array([np.random.permutation(4) for si in range(nRows)])
                codes[showEight] = 4
                symbolPlan.extend(codes.reshape(groupSize, nSymbolSteps, 4).tolist())
            
            # Check the actual code matrix before the first trial.
            if nTrials == 40:
                for offset in (0, 20):
                    counts = pairCounts[offset:offset + 20]
                    if 100 * sum(k > 0 for k in counts) != pairPercent * 20:
                        raise ValueError("Wrong percentage of trials containing pairs")
                    if sum(counts) != 26:
                        raise ValueError("Expected 26 pairs per hand")
                    planned8s = (np.asarray(symbolPlan[offset:offset + 20]) == 4)
                    if not np.all(planned8s.sum(axis=(0, 1)) == 146):
                        raise ValueError("Unequal or unexpected number of 8s")
            
            
            if eog_calib and conditions.thisN % 4 == 0:
                trigger_start = None
                # Choose calibration layout
                calib_layout = "x"     # "x" (horizontal only) or "grid" (2D)
            
                x_points = [-ecc[1], -ecc[0], -1, 0, 1, ecc[0], ecc[1]]   # or build from ecc + extras
            
                # If you ever need a 2D grid later
                nx, ny = 5, 5
                x_max, y_max = max(x_points), max(x_points)   # deg (set once)
            
                calibration_positions = make_positions(calib_layout)
                # Extract and sort x coordinates
                x_positions = sorted(x for x, y in calibration_positions)
                x_to_axis_index = {x: i for i, x in enumerate(x_positions)}
                
                shuffle(calibration_positions)
                # ensure center first (optional)
                calibration_positions = [p for p in calibration_positions if p != (0.0, 0.0)]
                calibration_positions.insert(0, (0.0, 0.0))
                
                # timing/state as before...
                fixation_hold_time = 0.5
                sample_time_default = 1.5
                sample_time_first = 2.0
            
                current_calib_index = 0
                phase = "hold"
                phase_start = 0.0
                calibration_done = False
            
                calib_dot.opacity = 1.0
                calib_dot.pos = calibration_positions[current_calib_index]
                current_x = calibration_positions[current_calib_index][0]
                trigN = '1'+ str(isTraining) + trigdic['calib'] + trigdic[str(x_to_axis_index[current_x])]
                light_dur = 0
                eyeTrackerTriggerSent = 0
            else:
                continueRoutine = False
            
            
            
            calib_text_on_screen.setText(task_texts['calib_text'])
            # store start times for cond_setup
            cond_setup.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
            cond_setup.tStart = globalClock.getTime(format='float')
            cond_setup.status = STARTED
            cond_setup.maxDuration = None
            # keep track of which components have finished
            cond_setupComponents = cond_setup.components
            for thisComponent in cond_setup.components:
                thisComponent.tStart = None
                thisComponent.tStop = None
                thisComponent.tStartRefresh = None
                thisComponent.tStopRefresh = None
                if hasattr(thisComponent, 'status'):
                    thisComponent.status = NOT_STARTED
            # reset timers
            t = 0
            _timeToFirstFrame = win.getFutureFlipTime(clock="now")
            frameN = -1
            
            # --- Run Routine "cond_setup" ---
            thisExp.currentRoutine = cond_setup
            cond_setup.forceEnded = routineForceEnded = not continueRoutine
            while continueRoutine:
                # if trial has changed, end Routine now
                if hasattr(thisCondition, 'status') and thisCondition.status == STOPPING:
                    continueRoutine = False
                # get current time
                t = routineTimer.getTime()
                tThisFlip = win.getFutureFlipTime(clock=routineTimer)
                tThisFlipGlobal = win.getFutureFlipTime(clock=None)
                frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
                # update/draw components on each frame
                # Run 'Each Frame' code from cond_setup_code
                #current_point = x_points.index(calibration_positions[current_calib_index][0])
                if frameN == 0:
                    light_trig_eog.status = FINISHED
                
                if t > 4:
                    # --- Key handling ---
                    keys = kb.getKeys()
                    if 'space' in keys and eog_calib:
                        # restart calibration
                        current_calib_index = 0
                        phase = "hold"
                        phase_start = t
                        calibration_done = False
                        
                        trigger_start = None       # Added
                        eyeTrackerTriggerSent = 0  # Added
                
                        if int(expInfo['EEG']):
                            port.setData(0)        # Reset any ongoing EEG trigger
                        
                        calib_dot.opacity = 1.0
                        calib_dot.pos = calibration_positions[current_calib_index]
                    # --- Calibration logic ---
                    if eog_calib and not calibration_done:
                        current_x = calibration_positions[current_calib_index][0]
                        current_point = x_points.index(current_x)
                
                        # durations
                        sample_duration = sample_time_first if current_calib_index == 0 else sample_time_default
                
                        # always keep dot at the current target
                        calib_dot.pos = calibration_positions[current_calib_index]
                
                        elapsed = t - phase_start
                
                        if phase == "hold":
                            # steady dot
                            calib_dot.lineWidth = 2.0
                
                            if elapsed >= fixation_hold_time:
                                phase = "sample"
                                phase_start = t
                                trigger_start = None
                
                        elif phase == "sample":
                            # pulse lineWidth a bit for visibility (purely cosmetic)
                            # smooth 0..1 progress through the sample window:
                            p = min(1.0, elapsed / sample_duration)
                            calib_dot.lineWidth = 5.0 + 5.0 * np.sin(2*np.pi * p -np.pi/4) 
                            
                            if trigger_start is None:
                                trigger_start = t
                                light_start_frame = frameN
                
                                # Determine the duration of the light trigger in frames
                                point_key = str(x_to_axis_index[current_x])
                                light_dur = round(int(trigdiclight[point_key]) *
                                                  int(expInfo['refreshRate']) / 240)
                
                            # EEG trigger
                            trigN = '1' + str(isTraining) + trigdic['calib'] + trigdic[point_key]
                            sendTrigger(t-trigger_start, trigN, expInfo['EEG'], 0.05)
                
                            # Light trigger
                            if expInfo['lightTrig'] and frameN-light_start_frame < light_dur:
                                light_trig_eog.draw()
                            if expInfo['eyeTracker'] and not eyeTrackerTriggerSent:
                                ioServer.sendMessageEvent(text = 'trial_start', category = 'calibration_'+str(x_to_axis_index[current_x]))
                                eyeTrackerTriggerSent = 1
                            if elapsed >= sample_duration:
                                # advance to next point
                                current_calib_index += 1
                                phase = "hold"
                                phase_start = t
                                trigger_start = None
                                eyeTrackerTriggerSent = 0
                
                                if current_calib_index >= len(calibration_positions):
                                    calibration_done = True
                                    calib_dot.opacity = 0.0  # hide dot when done
                                    continueRoutine = False
                
                        calib_dot.draw()
                
                # *calib_dot* updates
                
                # if calib_dot is starting this frame...
                if calib_dot.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                    # keep track of start time/frame for later
                    calib_dot.frameNStart = frameN  # exact frame index
                    calib_dot.tStart = t  # local t and not account for scr refresh
                    calib_dot.tStartRefresh = tThisFlipGlobal  # on global time
                    win.timeOnFlip(calib_dot, 'tStartRefresh')  # time at next scr refresh
                    # add timestamp to datafile
                    thisExp.timestampOnFlip(win, 'calib_dot.started')
                    # update status
                    calib_dot.status = STARTED
                    calib_dot.setAutoDraw(True)
                
                # if calib_dot is active this frame...
                if calib_dot.status == STARTED:
                    # update params
                    pass
                
                # *calib_text_on_screen* updates
                
                # if calib_text_on_screen is starting this frame...
                if calib_text_on_screen.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                    # keep track of start time/frame for later
                    calib_text_on_screen.frameNStart = frameN  # exact frame index
                    calib_text_on_screen.tStart = t  # local t and not account for scr refresh
                    calib_text_on_screen.tStartRefresh = tThisFlipGlobal  # on global time
                    win.timeOnFlip(calib_text_on_screen, 'tStartRefresh')  # time at next scr refresh
                    # add timestamp to datafile
                    thisExp.timestampOnFlip(win, 'calib_text_on_screen.started')
                    # update status
                    calib_text_on_screen.status = STARTED
                    calib_text_on_screen.setAutoDraw(True)
                
                # if calib_text_on_screen is active this frame...
                if calib_text_on_screen.status == STARTED:
                    # update params
                    pass
                
                # if calib_text_on_screen is stopping this frame...
                if calib_text_on_screen.status == STARTED:
                    # is it time to stop? (based on global clock, using actual start)
                    if tThisFlipGlobal > calib_text_on_screen.tStartRefresh + 2-frameTolerance:
                        # keep track of stop time/frame for later
                        calib_text_on_screen.tStop = t  # not accounting for scr refresh
                        calib_text_on_screen.tStopRefresh = tThisFlipGlobal  # on global time
                        calib_text_on_screen.frameNStop = frameN  # exact frame index
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'calib_text_on_screen.stopped')
                        # update status
                        calib_text_on_screen.status = FINISHED
                        calib_text_on_screen.setAutoDraw(False)
                
                # *light_trig_eog* updates
                
                # if light_trig_eog is starting this frame...
                if light_trig_eog.status == NOT_STARTED and expInfo['lightTrig']:
                    # keep track of start time/frame for later
                    light_trig_eog.frameNStart = frameN  # exact frame index
                    light_trig_eog.tStart = t  # local t and not account for scr refresh
                    light_trig_eog.tStartRefresh = tThisFlipGlobal  # on global time
                    win.timeOnFlip(light_trig_eog, 'tStartRefresh')  # time at next scr refresh
                    # add timestamp to datafile
                    thisExp.timestampOnFlip(win, 'light_trig_eog.started')
                    # update status
                    light_trig_eog.status = STARTED
                    light_trig_eog.setAutoDraw(True)
                
                # if light_trig_eog is active this frame...
                if light_trig_eog.status == STARTED:
                    # update params
                    pass
                
                # if light_trig_eog is stopping this frame...
                if light_trig_eog.status == STARTED:
                    if frameN >= (light_trig_eog.frameNStart + int(light_dur)):
                        # keep track of stop time/frame for later
                        light_trig_eog.tStop = t  # not accounting for scr refresh
                        light_trig_eog.tStopRefresh = tThisFlipGlobal  # on global time
                        light_trig_eog.frameNStop = frameN  # exact frame index
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'light_trig_eog.stopped')
                        # update status
                        light_trig_eog.status = FINISHED
                        light_trig_eog.setAutoDraw(False)
                
                # check for quit (typically the Esc key)
                if defaultKeyboard.getKeys(keyList=["escape"]):
                    thisExp.status = FINISHED
                if thisExp.status == FINISHED or endExpNow:
                    endExperiment(thisExp, win=win)
                    return
                # pause experiment here if requested
                if thisExp.status == PAUSED:
                    pauseExperiment(
                        thisExp=thisExp, 
                        win=win, 
                        timers=[routineTimer, globalClock], 
                        currentRoutine=cond_setup,
                    )
                    # skip the frame we paused on
                    continue
                
                # has a Component requested the Routine to end?
                if not continueRoutine:
                    cond_setup.forceEnded = routineForceEnded = True
                # has the Routine been forcibly ended?
                if cond_setup.forceEnded or routineForceEnded:
                    break
                # has every Component finished?
                continueRoutine = False
                for thisComponent in cond_setup.components:
                    if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                        continueRoutine = True
                        break  # at least one component has not yet finished
                
                # refresh the screen
                if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                    win.flip()
            
            # --- Ending Routine "cond_setup" ---
            for thisComponent in cond_setup.components:
                if hasattr(thisComponent, "setAutoDraw"):
                    thisComponent.setAutoDraw(False)
            # store stop times for cond_setup
            cond_setup.tStop = globalClock.getTime(format='float')
            cond_setup.tStopRefresh = tThisFlipGlobal
            # the Routine "cond_setup" was not non-slip safe, so reset the non-slip timer
            routineTimer.reset()
            
            # set up handler to look after randomisation of conditions etc
            trials = data.TrialHandler2(
                name='trials',
                nReps=nTrials, 
                method='random', 
                extraInfo=expInfo, 
                originPath=-1, 
                trialList=[None], 
                seed=None, 
                isTrials=True, 
            )
            thisExp.addLoop(trials)  # add the loop to the experiment
            thisTrial = trials.trialList[0]  # so we can initialise stimuli with some values
            # abbreviate parameter names if possible (e.g. rgb = thisTrial.rgb)
            if thisTrial != None:
                for paramName in thisTrial:
                    globals()[paramName] = thisTrial[paramName]
            if thisSession is not None:
                # if running in a Session with a Liaison client, send data up to now
                thisSession.sendExperimentData()
            
            for thisTrial in trials:
                trials.status = STARTED
                if hasattr(thisTrial, 'status'):
                    thisTrial.status = STARTED
                currentLoop = trials
                thisExp.timestampOnFlip(win, 'thisRow.t', format=globalClock.format)
                if thisSession is not None:
                    # if running in a Session with a Liaison client, send data up to now
                    thisSession.sendExperimentData()
                # abbreviate parameter names if possible (e.g. rgb = thisTrial.rgb)
                if thisTrial != None:
                    for paramName in thisTrial:
                        globals()[paramName] = thisTrial[paramName]
                
                # --- Prepare to start Routine "cond_intro" ---
                # create an object to store info about Routine cond_intro
                cond_intro = data.Routine(
                    name='cond_intro',
                    components=[text_block_above, key_block_intro, text_block_below, please_fixate],
                )
                cond_intro.status = NOT_STARTED
                continueRoutine = True
                # update component parameters for each repeat
                # Run 'Begin Routine' code from hands
                #rects.colors=([0.5, 0.5, 0.5])
                
                halfOftrials = int(nTrials/2)
                lowTrainingProportion = 1/4
                
                # Randomize hands before each block
                if not trials.thisN:
                    hand_list = [0,1]
                    shuffle(hand_list)
                
                if trials.thisN > halfOftrials-1:
                    current_hand = hands_in_translation[hand_list[0]] # for presenting
                    save_hand = hands[hand_list[0]] # for saving
                    fb_pairs_msg = pair_snd_translation[1]
                    fb_sound_msg = feedback_snd_translation[0]
                    slowedDowntrials = 0
                else:
                    if trials.thisN < halfOftrials*lowTrainingProportion and trainingSession and conditions.thisN < 8:
                        slow_msg = slow_text_in_translation +' '+ str(math.ceil(halfOftrials*lowTrainingProportion))
                        symShowFrames = 11*frameConst*3
                        waitNextPairFrames = 54*frameConst*3
                        flipAfterEvery = [element * (frameConst*3) for element in flipAfterOriginal]
                        stimDur = 3.1*3 + waitRespTime
                        slowedDowntrials = 1
                    else:
                        slow_msg = ''
                        symShowFrames = 11*frameConst
                        waitNextPairFrames = 54*frameConst
                        flipAfterEvery = [element * frameConst for element in flipAfterOriginal]
                        stimDur = 3.1 + waitRespTime
                        slowedDowntrials = 0
                    current_hand = hands_in_translation[hand_list[1]]
                    save_hand = hands[hand_list[1]]
                    fb_pairs_msg = pair_snd_translation[0]
                    fb_sound_msg = feedback_snd_translation[0]
                
                if isTraining and conditions.thisN > 2 and not trainingSession:
                    fb_pairs_msg = pair_snd_translation[1]
                    fb_sound_msg = feedback_snd_translation[1]
                elif conditions.thisN > 7 and trainingSession:
                    fb_pairs_msg = pair_snd_translation[1]
                    fb_sound_msg = feedback_snd_translation[1]
                
                if not isTraining:
                    fb_pairs_msg = ''
                    fb_sound_msg = ''
                
                # Define numbers to draw
                numbers = ['1', '2', '3', '4']
                
                # Create TextStim objects for each number
                text_stims = []
                for num, pos in zip(numbers, xys):
                    text_stim = visual.TextStim(
                        win=win,
                        text=num,
                        pos=pos,
                        color='black',
                        height=1.0  # Adjust as needed
                    )
                    text_stims.append(text_stim)
                text_block_above.setText(task_texts['cond_text_attend'] + ' ' + attendCond)
                # create starting attributes for key_block_intro
                key_block_intro.keys = []
                key_block_intro.rt = []
                _key_block_intro_allKeys = []
                text_block_below.setText(task_texts['cond_text_hand'] + ' ' + current_hand + '\n' + fb_pairs_msg + '\n' + fb_sound_msg + '\n' + slow_msg)
                please_fixate.setColor([mLum, mLum, mLum], colorSpace='rgb')
                please_fixate.setText(task_texts['gaze'])
                # store start times for cond_intro
                cond_intro.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
                cond_intro.tStart = globalClock.getTime(format='float')
                cond_intro.status = STARTED
                cond_intro.maxDuration = presentInstructionsFor
                # skip Routine cond_intro if its 'Skip if' condition is True
                cond_intro.skipped = continueRoutine and not (trials.thisN != int(nTrials/2) and trials.thisN != 0)
                continueRoutine = cond_intro.skipped
                # keep track of which components have finished
                cond_introComponents = cond_intro.components
                for thisComponent in cond_intro.components:
                    thisComponent.tStart = None
                    thisComponent.tStop = None
                    thisComponent.tStartRefresh = None
                    thisComponent.tStopRefresh = None
                    if hasattr(thisComponent, 'status'):
                        thisComponent.status = NOT_STARTED
                # reset timers
                t = 0
                _timeToFirstFrame = win.getFutureFlipTime(clock="now")
                frameN = -1
                
                # --- Run Routine "cond_intro" ---
                thisExp.currentRoutine = cond_intro
                cond_intro.forceEnded = routineForceEnded = not continueRoutine
                while continueRoutine:
                    # if trial has changed, end Routine now
                    if hasattr(thisTrial, 'status') and thisTrial.status == STOPPING:
                        continueRoutine = False
                    # get current time
                    t = routineTimer.getTime()
                    tThisFlip = win.getFutureFlipTime(clock=routineTimer)
                    tThisFlipGlobal = win.getFutureFlipTime(clock=None)
                    frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
                    # update/draw components on each frame
                    # is it time to end the Routine? (based on local clock)
                    if tThisFlip > cond_intro.maxDuration-frameTolerance:
                        cond_intro.maxDurationReached = True
                        continueRoutine = False
                    # Run 'Each Frame' code from hands
                    rects.draw() # Present the boxes
                    
                    # Draw all numbers
                    for stim in text_stims:
                        stim.draw()
                    
                    # *text_block_above* updates
                    
                    # if text_block_above is starting this frame...
                    if text_block_above.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        text_block_above.frameNStart = frameN  # exact frame index
                        text_block_above.tStart = t  # local t and not account for scr refresh
                        text_block_above.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(text_block_above, 'tStartRefresh')  # time at next scr refresh
                        # update status
                        text_block_above.status = STARTED
                        text_block_above.setAutoDraw(True)
                    
                    # if text_block_above is active this frame...
                    if text_block_above.status == STARTED:
                        # update params
                        pass
                    
                    # *key_block_intro* updates
                    waitOnFlip = False
                    
                    # if key_block_intro is starting this frame...
                    if key_block_intro.status == NOT_STARTED and tThisFlip >= 0.5-frameTolerance:
                        # keep track of start time/frame for later
                        key_block_intro.frameNStart = frameN  # exact frame index
                        key_block_intro.tStart = t  # local t and not account for scr refresh
                        key_block_intro.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(key_block_intro, 'tStartRefresh')  # time at next scr refresh
                        # update status
                        key_block_intro.status = STARTED
                        # keyboard checking is just starting
                        waitOnFlip = True
                        win.callOnFlip(key_block_intro.clock.reset)  # t=0 on next screen flip
                        win.callOnFlip(key_block_intro.clearEvents, eventType='keyboard')  # clear events on next screen flip
                    if key_block_intro.status == STARTED and not waitOnFlip:
                        theseKeys = key_block_intro.getKeys(keyList=['space'], ignoreKeys=["escape"], waitRelease=False)
                        _key_block_intro_allKeys.extend(theseKeys)
                        if len(_key_block_intro_allKeys):
                            key_block_intro.keys = _key_block_intro_allKeys[-1].name  # just the last key pressed
                            key_block_intro.rt = _key_block_intro_allKeys[-1].rt
                            key_block_intro.duration = _key_block_intro_allKeys[-1].duration
                            # a response ends the routine
                            continueRoutine = False
                    
                    # *text_block_below* updates
                    
                    # if text_block_below is starting this frame...
                    if text_block_below.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        text_block_below.frameNStart = frameN  # exact frame index
                        text_block_below.tStart = t  # local t and not account for scr refresh
                        text_block_below.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(text_block_below, 'tStartRefresh')  # time at next scr refresh
                        # update status
                        text_block_below.status = STARTED
                        text_block_below.setAutoDraw(True)
                    
                    # if text_block_below is active this frame...
                    if text_block_below.status == STARTED:
                        # update params
                        pass
                    
                    # *please_fixate* updates
                    
                    # if please_fixate is starting this frame...
                    if please_fixate.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        please_fixate.frameNStart = frameN  # exact frame index
                        please_fixate.tStart = t  # local t and not account for scr refresh
                        please_fixate.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(please_fixate, 'tStartRefresh')  # time at next scr refresh
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'please_fixate.started')
                        # update status
                        please_fixate.status = STARTED
                        please_fixate.setAutoDraw(True)
                    
                    # if please_fixate is active this frame...
                    if please_fixate.status == STARTED:
                        # update params
                        pass
                    
                    # check for quit (typically the Esc key)
                    if defaultKeyboard.getKeys(keyList=["escape"]):
                        thisExp.status = FINISHED
                    if thisExp.status == FINISHED or endExpNow:
                        endExperiment(thisExp, win=win)
                        return
                    # pause experiment here if requested
                    if thisExp.status == PAUSED:
                        pauseExperiment(
                            thisExp=thisExp, 
                            win=win, 
                            timers=[routineTimer, globalClock], 
                            currentRoutine=cond_intro,
                        )
                        # skip the frame we paused on
                        continue
                    
                    # has a Component requested the Routine to end?
                    if not continueRoutine:
                        cond_intro.forceEnded = routineForceEnded = True
                    # has the Routine been forcibly ended?
                    if cond_intro.forceEnded or routineForceEnded:
                        break
                    # has every Component finished?
                    continueRoutine = False
                    for thisComponent in cond_intro.components:
                        if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                            continueRoutine = True
                            break  # at least one component has not yet finished
                    
                    # refresh the screen
                    if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                        win.flip()
                
                # --- Ending Routine "cond_intro" ---
                for thisComponent in cond_intro.components:
                    if hasattr(thisComponent, "setAutoDraw"):
                        thisComponent.setAutoDraw(False)
                # store stop times for cond_intro
                cond_intro.tStop = globalClock.getTime(format='float')
                cond_intro.tStopRefresh = tThisFlipGlobal
                # check responses
                if key_block_intro.keys in ['', [], None]:  # No response was made
                    key_block_intro.keys = None
                trials.addData('key_block_intro.keys',key_block_intro.keys)
                if key_block_intro.keys != None:  # we had a response
                    trials.addData('key_block_intro.rt', key_block_intro.rt)
                    trials.addData('key_block_intro.duration', key_block_intro.duration)
                # the Routine "cond_intro" was not non-slip safe, so reset the non-slip timer
                routineTimer.reset()
                
                # --- Prepare to start Routine "iti" ---
                # create an object to store info about Routine iti
                iti = data.Routine(
                    name='iti',
                    components=[fix_iti],
                )
                iti.status = NOT_STARTED
                continueRoutine = True
                # update component parameters for each repeat
                # Run 'Begin Routine' code from iti_code
                shuffle(randImage)
                rects.opacities = 1 # Set the opacity back up for all the boxes 
                absNumOfTrials += 1 # Increase the trial counter by 1
                thisExp.addData('absNumOfTrials', absNumOfTrials) # Send info about trial number to the data file
                
                if fb_pairs_msg:
                    if fb_pairs_msg == pair_snd_translation[0]:
                        fb_pairs_save = 'on'
                        thisExp.addData('sndPairs', fb_pairs_save)
                    else:
                        fb_pairs_save = 'off'
                        thisExp.addData('sndPairs', fb_pairs_save)
                    if fb_sound_msg == feedback_snd_translation[0]:
                        sndFeedback_save = 'on'
                        thisExp.addData('sndFeedback', sndFeedback_save)
                    else:
                        sndFeedback_save = 'off'
                        thisExp.addData('sndFeedback', sndFeedback_save)
                else:
                    fb_pairs_save = 'off'
                    sndFeedback_save = 'off'
                    thisExp.addData('sndPairs', fb_pairs_save)
                    thisExp.addData('sndFeedback', sndFeedback_save)
                fix_iti.setColor([mLum, mLum, mLum], colorSpace='rgb')
                # store start times for iti
                iti.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
                iti.tStart = globalClock.getTime(format='float')
                iti.status = STARTED
                thisExp.addData('iti.started', iti.tStart)
                iti.maxDuration = None
                # keep track of which components have finished
                itiComponents = iti.components
                for thisComponent in iti.components:
                    thisComponent.tStart = None
                    thisComponent.tStop = None
                    thisComponent.tStartRefresh = None
                    thisComponent.tStopRefresh = None
                    if hasattr(thisComponent, 'status'):
                        thisComponent.status = NOT_STARTED
                # reset timers
                t = 0
                _timeToFirstFrame = win.getFutureFlipTime(clock="now")
                frameN = -1
                
                # --- Run Routine "iti" ---
                thisExp.currentRoutine = iti
                iti.forceEnded = routineForceEnded = not continueRoutine
                while continueRoutine and routineTimer.getTime() < 2.0:
                    # if trial has changed, end Routine now
                    if hasattr(thisTrial, 'status') and thisTrial.status == STOPPING:
                        continueRoutine = False
                    # get current time
                    t = routineTimer.getTime()
                    tThisFlip = win.getFutureFlipTime(clock=routineTimer)
                    tThisFlipGlobal = win.getFutureFlipTime(clock=None)
                    frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
                    # update/draw components on each frame
                    # Run 'Each Frame' code from iti_code
                    rects.draw() 
                    
                    # if you see a plip in the brightness during the iti
                    # use this instead
                    #if frameN > 0:
                    #    rects.draw() # Presents place holders (white boxes)
                    
                    # *fix_iti* updates
                    
                    # if fix_iti is starting this frame...
                    if fix_iti.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        fix_iti.frameNStart = frameN  # exact frame index
                        fix_iti.tStart = t  # local t and not account for scr refresh
                        fix_iti.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(fix_iti, 'tStartRefresh')  # time at next scr refresh
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'fix_iti.started')
                        # update status
                        fix_iti.status = STARTED
                        fix_iti.setAutoDraw(True)
                    
                    # if fix_iti is active this frame...
                    if fix_iti.status == STARTED:
                        # update params
                        pass
                    
                    # if fix_iti is stopping this frame...
                    if fix_iti.status == STARTED:
                        # is it time to stop? (based on global clock, using actual start)
                        if tThisFlipGlobal > fix_iti.tStartRefresh + 2-frameTolerance:
                            # keep track of stop time/frame for later
                            fix_iti.tStop = t  # not accounting for scr refresh
                            fix_iti.tStopRefresh = tThisFlipGlobal  # on global time
                            fix_iti.frameNStop = frameN  # exact frame index
                            # add timestamp to datafile
                            thisExp.timestampOnFlip(win, 'fix_iti.stopped')
                            # update status
                            fix_iti.status = FINISHED
                            fix_iti.setAutoDraw(False)
                    
                    # check for quit (typically the Esc key)
                    if defaultKeyboard.getKeys(keyList=["escape"]):
                        thisExp.status = FINISHED
                    if thisExp.status == FINISHED or endExpNow:
                        endExperiment(thisExp, win=win)
                        return
                    # pause experiment here if requested
                    if thisExp.status == PAUSED:
                        pauseExperiment(
                            thisExp=thisExp, 
                            win=win, 
                            timers=[routineTimer, globalClock], 
                            currentRoutine=iti,
                        )
                        # skip the frame we paused on
                        continue
                    
                    # has a Component requested the Routine to end?
                    if not continueRoutine:
                        iti.forceEnded = routineForceEnded = True
                    # has the Routine been forcibly ended?
                    if iti.forceEnded or routineForceEnded:
                        break
                    # has every Component finished?
                    continueRoutine = False
                    for thisComponent in iti.components:
                        if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                            continueRoutine = True
                            break  # at least one component has not yet finished
                    
                    # refresh the screen
                    if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                        win.flip()
                
                # --- Ending Routine "iti" ---
                for thisComponent in iti.components:
                    if hasattr(thisComponent, "setAutoDraw"):
                        thisComponent.setAutoDraw(False)
                # store stop times for iti
                iti.tStop = globalClock.getTime(format='float')
                iti.tStopRefresh = tThisFlipGlobal
                thisExp.addData('iti.stopped', iti.tStop)
                # using non-slip timing so subtract the expected duration of this Routine (unless ended on request)
                if iti.maxDurationReached:
                    routineTimer.addTime(-iti.maxDuration)
                elif iti.forceEnded:
                    routineTimer.reset()
                else:
                    routineTimer.addTime(-2.000000)
                
                # --- Prepare to start Routine "trial" ---
                # create an object to store info about Routine trial
                trial = data.Routine(
                    name='trial',
                    components=[fix_trial, roi, light_trig],
                )
                trial.status = NOT_STARTED
                continueRoutine = True
                # update component parameters for each repeat
                # Run 'Begin Routine' code from presentStim
                #rects.colors=([1.0, 1.0, 1.0])
                
                plannedPairSteps = pairPlan[trials.thisN] # frameCount = 0
                
                responseGiven = False
                targetPair = False
                nrOfEntries = 0
                cond = [pos2attLeft-1, pos2attRight-1]
                counter = 0
                opacities = [0,0,0,0]
                switchTime = 0
                t2 = 0
                
                # Response window in seconds
                MIN_RT = 0.250
                MAX_RT = 1.000
                
                eventType = None         # 'hit', 'fa', or None
                eventOnset = None
                eventResponded = False
                
                eventOnset = None
                eventResponded = False
                
                # ADDED: store recent lure onsets
                lureOnsets = []
                
                # List of components
                # imList = [image_a, image_b, image_c, image_d] # test v 24-08-26
                
                # Test version start
                # Which symbol is currently shown at each of the four locations.
                # 0-3 = non-target symbols, 4 = target
                currentSymbols = [0, 0, 0, 0]
                
                # Whether symbols should currently be visible
                symbolsVisible = True
                
                #test version end
                
                #trigN = '1'+ trigdic['start'] + trigdic[attendCond] + trigdic[save_hand] + trigdic['notResp']
                trigN = '1'+ str(isTraining) + trigdic['start'] + trigdic[attendCond]
                
                # Make all the symbols visible
                #for im in imList:
                #    im.opacity = 1
                
                
                # keys = kb.getKeys()
                kb.clearEvents()
                
                allPresentedSymbols = list()
                
                if int(expInfo['testRun']):
                    RTs = [(i + 1) + random() for i in range(randint(1, 3))]
                    nDummyResponses = 0
                
                if expInfo['eyeTracker'] == '1':
                    eyeTrackerTriggerSent = 0
                
                
                fix_trial.setColor([mLum, mLum, mLum], colorSpace='rgb')
                # clear any previous roi data
                roi.reset()
                # store start times for trial
                trial.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
                trial.tStart = globalClock.getTime(format='float')
                trial.status = STARTED
                thisExp.addData('trial.started', trial.tStart)
                trial.maxDuration = None
                # keep track of which components have finished
                trialComponents = trial.components
                for thisComponent in trial.components:
                    thisComponent.tStart = None
                    thisComponent.tStop = None
                    thisComponent.tStartRefresh = None
                    thisComponent.tStopRefresh = None
                    if hasattr(thisComponent, 'status'):
                        thisComponent.status = NOT_STARTED
                # reset timers
                t = 0
                _timeToFirstFrame = win.getFutureFlipTime(clock="now")
                frameN = -1
                
                # --- Run Routine "trial" ---
                thisExp.currentRoutine = trial
                trial.forceEnded = routineForceEnded = not continueRoutine
                while continueRoutine:
                    # if trial has changed, end Routine now
                    if hasattr(thisTrial, 'status') and thisTrial.status == STOPPING:
                        continueRoutine = False
                    # get current time
                    t = routineTimer.getTime()
                    tThisFlip = win.getFutureFlipTime(clock=routineTimer)
                    tThisFlipGlobal = win.getFutureFlipTime(clock=None)
                    frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
                    # update/draw components on each frame
                    # Run 'Each Frame' code from presentStim
                    sendTrigger(t-t2, trigN, expInfo['EEG'], 0.05)
                    
                    if expInfo['eyeTracker'] == '1' and not eyeTrackerTriggerSent:
                        ioServer.sendMessageEvent(text = 'trial_start', category = str(isTraining)+'_'+attendCond)
                        eyeTrackerTriggerSent = 1
                    
                    rects.draw()  # Present the boxes
                    
                    # List of default opacities, this will be written over for one frame by checkOpaStatus if necessary
                    # This is just to keep the duration of "on frame" ~ 1000/60 ms (1000/60.8 in original)
                    if sum(opacities) and frameConst-counter <= 1:  # frameConst == 1 on 60 Hz
                        opacities = [0, 0, 0, 0]
                        counter = 0
                    elif sum(opacities):
                        counter += 1
                    
                    # Sync at 533.3(3) ms after the start
                    frameNow = startFrame + frameN
                    
                    # Change the opacity based cycle duration in frames
                    opacities = checkOpaStatus(opacities, flipAfterEvery, frameNow)  # fAE == [4, 7, 3, 5] by default
                    
                    # Change the opacity of the boxes based on checkOpaStatus()
                    if t <= stimDur - waitRespTime:
                        rects.opacities = opacities
                    else:  # If the presentation is over set back to 1
                        rects.opacities = 1
                    #    rects.colors=([0.5, 0.5, 0.5])
                    
                    # -----------------------------
                    # Change symbol after every 183.3(3) ms
                    # -----------------------------
                    if (frameN % symShowFrames == 0 and t <= stimDur - waitRespTime
                            and len(allPresentedSymbols) < nSymbolSteps):
                        stepNow = len(allPresentedSymbols)
                        att0, att1 = cond
                    
                        randomSet = symbolPlan[trials.thisN][stepNow].copy()
                    
                        # Score the actual four codes after any changes.
                        is_target = [symbol == 4 for symbol in randomSet]
                        hit_now = is_target[att0] and is_target[att1]
                        if hit_now:
                            targetPair = True
                            eventOnset = t
                            eventResponded = False
                            lureOnsets = []
                    
                        currentSymbols = randomSet.copy()
                        single_attended = is_target[att0] ^ is_target[att1]
                        middle_target = (
                            abs(att1 - att0) == 2
                            and is_target[(att0 + att1) // 2]
                        )
                        lure_now = (single_attended or middle_target) and not hit_now
                        if lure_now and eventOnset is None:
                            lureOnsets.append(t)
                        lureOnsets = [onset for onset in lureOnsets if t - onset <= MAX_RT]
                    
                        allPresentedSymbols.append(currentSymbols.copy())
                        if fb_pairs_save == 'on' and hit_now:
                            mySound = sound.Sound('A', octave=3, hamming=True, speaker='Speaker',
                                                  secs=0.100, volume=vol)
                            mySound.play()
                    
                    
                    # -----------------------------
                    # Check keys (keep original testRun simulation structure)
                    # -----------------------------
                    if int(expInfo['testRun']):
                        if len(RTs) > nDummyResponses and t >= RTs[nDummyResponses]:
                            simulated_key = keyboard.KeyPress(name='space', code='space', tDown=t)  # Simulate keypress
                            keys = [simulated_key]  # Mimic PsychoPy key structure
                            nDummyResponses += 1
                        else:
                            keys = 0
                    else:
                        keys = kb.getKeys(keyList=['space'], waitRelease=False)
                    #    keys = kb.getKeys()
                    
                    if keys:
                        if 'space' in keys[-1].name:
                            trigN = '1' + str(isTraining) + trigdic['resp'] + trigdic[attendCond]
                            t2 = t
                            responseGiven = True
                            if not isTraining:
                                sendTrigger(t-t2, trigN, expInfo['EEG'], 0.05)
                    
                            # RT relative to active target-pair epoch
                            rt = None
                            if eventOnset is not None:
                                rt = t - eventOnset
                    
                            in_window = (rt is not None) and (MIN_RT <= rt <= MAX_RT)
                    
                            # FA window relative to recent lure onsets
                            valid_lure_rts = [
                                t - onset for onset in lureOnsets
                                if MIN_RT <= (t - onset) <= MAX_RT
                            ]
                    
                            fa_in_window = (eventOnset is None) and (len(valid_lure_rts) > 0)
                    
                            # -----------------------------
                            # Scoring
                            # -----------------------------
                            if in_window and (not eventResponded):
                    
                                # HIT
                                addData(rt, True, sndFeedback_save, fb_pairs_save, absNumOfTrials, nrOfEntries, slowedDowntrials, isTraining, 1)
                                nrOfEntries += 1
                    
                                eventResponded = True
                                eventOnset = None
                                lureOnsets = []
                    
                    #            if isTraining and conditions.thisN < 3:
                                if sndFeedback_save == 'on':
                                    mySound = sound.Sound('A', octave=4, hamming=True,
                                                          speaker='Speaker', secs=0.100, volume=vol)
                                    mySound.play()
                    
                            elif fa_in_window:
                    
                                # FALSE ALARM to recent lure event
                                fa_rt = min(valid_lure_rts)
                    
                                addData('false alarm', False, sndFeedback_save, fb_pairs_save, absNumOfTrials, nrOfEntries, slowedDowntrials, isTraining, 0)
                                nrOfEntries += 1
                    
                                lureOnsets = []
                    
                            # else: ignore
                    
                        elif 'escape' in keys[-1].name:
                            core.quit()
                    
                    # -----------------------------
                    # Miss-by-timeout
                    # Place AFTER key handling
                    # -----------------------------
                    if (eventOnset is not None) and (not eventResponded) and ((t - eventOnset) > MAX_RT):
                        addData('miss', True, sndFeedback_save, fb_pairs_save, absNumOfTrials, nrOfEntries, slowedDowntrials, isTraining, 0)
                        nrOfEntries += 1
                    
                        eventResponded = True
                        eventOnset = None
                        lureOnsets = []
                    
                    if t <= stimDur - waitRespTime:
                        for pos_idx, symbol_idx in enumerate(currentSymbols):
                            stim_bank[pos_idx][symbol_idx].draw()
                    
                    ## Do not show the symbols if the presentation is over (response will be still recorded)
                    #if t > stimDur - waitRespTime and imList[0].opacity:
                    #    for im in imList:
                    #        im.opacity = 0
                    if frameN == 0 and (isTraining or not int(expInfo['lightTrig'])):
                        light_trig.status = FINISHED
                    
                    # *fix_trial* updates
                    
                    # if fix_trial is starting this frame...
                    if fix_trial.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        fix_trial.frameNStart = frameN  # exact frame index
                        fix_trial.tStart = t  # local t and not account for scr refresh
                        fix_trial.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(fix_trial, 'tStartRefresh')  # time at next scr refresh
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'fix_trial.started')
                        # update status
                        fix_trial.status = STARTED
                        fix_trial.setAutoDraw(True)
                    
                    # if fix_trial is active this frame...
                    if fix_trial.status == STARTED:
                        # update params
                        pass
                    
                    # if fix_trial is stopping this frame...
                    if fix_trial.status == STARTED:
                        # is it time to stop? (based on global clock, using actual start)
                        if tThisFlipGlobal > fix_trial.tStartRefresh + stimDur-frameTolerance:
                            # keep track of stop time/frame for later
                            fix_trial.tStop = t  # not accounting for scr refresh
                            fix_trial.tStopRefresh = tThisFlipGlobal  # on global time
                            fix_trial.frameNStop = frameN  # exact frame index
                            # add timestamp to datafile
                            thisExp.timestampOnFlip(win, 'fix_trial.stopped')
                            # update status
                            fix_trial.status = FINISHED
                            fix_trial.setAutoDraw(False)
                    
                    # if roi is starting this frame...
                    if roi.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
                        # keep track of start time/frame for later
                        roi.frameNStart = frameN  # exact frame index
                        roi.tStart = t  # local t and not account for scr refresh
                        roi.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(roi, 'tStartRefresh')  # time at next scr refresh
                        # update status
                        roi.status = STARTED
                        roi.setAutoDraw(True)
                    
                    # if roi is active this frame...
                    if roi.status == STARTED:
                        # update params
                        pass
                        # check whether roi has been looked in
                        if roi.isLookedIn:
                            if not roi.wasLookedIn:
                                roi.timesOn.append(roi.clock.getTime()) # store time of first look
                                roi.timesOff.append(roi.clock.getTime()) # store time looked until
                            else:
                                roi.timesOff[-1] = roi.clock.getTime() # update time looked until
                            roi.wasLookedIn = True  # if roi is still looked at next frame, it is not a new look
                        else:
                            if roi.wasLookedIn:
                                roi.timesOff[-1] = roi.clock.getTime() # update time looked until
                            roi.wasLookedIn = False  # if roi is looked at next frame, it is a new look
                    else:
                        roi.clock.reset() # keep clock at 0 if roi hasn't started / has finished
                        roi.wasLookedIn = False  # if roi is looked at next frame, it is a new look
                    
                    # if roi is stopping this frame...
                    if roi.status == STARTED:
                        # is it time to stop? (based on global clock, using actual start)
                        if tThisFlipGlobal > roi.tStartRefresh + 3.1-frameTolerance:
                            # keep track of stop time/frame for later
                            roi.tStop = t  # not accounting for scr refresh
                            roi.tStopRefresh = tThisFlipGlobal  # on global time
                            roi.frameNStop = frameN  # exact frame index
                            # update status
                            roi.status = FINISHED
                            roi.setAutoDraw(False)
                    
                    # *light_trig* updates
                    
                    # if light_trig is starting this frame...
                    if light_trig.status == NOT_STARTED and expInfo['lightTrig'] and (isTraining == 0):
                        # keep track of start time/frame for later
                        light_trig.frameNStart = frameN  # exact frame index
                        light_trig.tStart = t  # local t and not account for scr refresh
                        light_trig.tStartRefresh = tThisFlipGlobal  # on global time
                        win.timeOnFlip(light_trig, 'tStartRefresh')  # time at next scr refresh
                        # add timestamp to datafile
                        thisExp.timestampOnFlip(win, 'light_trig.started')
                        # update status
                        light_trig.status = STARTED
                        light_trig.setAutoDraw(True)
                    
                    # if light_trig is active this frame...
                    if light_trig.status == STARTED:
                        # update params
                        pass
                    
                    # if light_trig is stopping this frame...
                    if light_trig.status == STARTED:
                        if frameN >= (light_trig.frameNStart + int(trigdiclight[attendCond])):
                            # keep track of stop time/frame for later
                            light_trig.tStop = t  # not accounting for scr refresh
                            light_trig.tStopRefresh = tThisFlipGlobal  # on global time
                            light_trig.frameNStop = frameN  # exact frame index
                            # add timestamp to datafile
                            thisExp.timestampOnFlip(win, 'light_trig.stopped')
                            # update status
                            light_trig.status = FINISHED
                            light_trig.setAutoDraw(False)
                    
                    # check for quit (typically the Esc key)
                    if defaultKeyboard.getKeys(keyList=["escape"]):
                        thisExp.status = FINISHED
                    if thisExp.status == FINISHED or endExpNow:
                        endExperiment(thisExp, win=win)
                        return
                    # pause experiment here if requested
                    if thisExp.status == PAUSED:
                        pauseExperiment(
                            thisExp=thisExp, 
                            win=win, 
                            timers=[routineTimer, globalClock], 
                            currentRoutine=trial,
                        )
                        # skip the frame we paused on
                        continue
                    
                    # has a Component requested the Routine to end?
                    if not continueRoutine:
                        trial.forceEnded = routineForceEnded = True
                    # has the Routine been forcibly ended?
                    if trial.forceEnded or routineForceEnded:
                        break
                    # has every Component finished?
                    continueRoutine = False
                    for thisComponent in trial.components:
                        if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                            continueRoutine = True
                            break  # at least one component has not yet finished
                    
                    # refresh the screen
                    if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
                        win.flip()
                
                # --- Ending Routine "trial" ---
                for thisComponent in trial.components:
                    if hasattr(thisComponent, "setAutoDraw"):
                        thisComponent.setAutoDraw(False)
                # store stop times for trial
                trial.tStop = globalClock.getTime(format='float')
                trial.tStopRefresh = tThisFlipGlobal
                thisExp.addData('trial.stopped', trial.tStop)
                # Run 'End Routine' code from presentStim
                thisExp.addData('allStim', [allPresentedSymbols])
                
                observedPairSteps = [
                    si for si, symbols in enumerate(allPresentedSymbols)
                    if symbols[cond[0]] == symbols[cond[1]] == 4
                ]
                thisExp.addData('absNumOfTrials', absNumOfTrials)
                thisExp.addData('isTraining', isTraining)
                thisExp.addData('hand', save_hand)
                thisExp.addData('pairPercent', pairPercent)
                thisExp.addData('plannedPairSteps', list(plannedPairSteps))
                thisExp.addData('observedPairSteps', observedPairSteps)
                thisExp.addData('nPairs', len(observedPairSteps))
                thisExp.addData('nUpdates', len(allPresentedSymbols))
                thisExp.addData('pairPlanOK', (
                    len(allPresentedSymbols) == nSymbolSteps
                    and observedPairSteps == list(plannedPairSteps)
                ))
                
                # Final check at end of trial to log missed responses
                if eventOnset is not None and not eventResponded:
                    addData('miss', True, sndFeedback_save, fb_pairs_save, absNumOfTrials,
                            nrOfEntries, slowedDowntrials, isTraining, 0)
                    nrOfEntries += 1
                    eventOnset = None
                    eventResponded = True
                elif not targetPair and not responseGiven and nrOfEntries == 0:
                    addData('correct rejection', False, sndFeedback_save, fb_pairs_save,
                            absNumOfTrials, nrOfEntries, slowedDowntrials, isTraining, 'CR')
                    nrOfEntries += 1
                trials.addData('roi.numLooks', roi.numLooks)
                if roi.numLooks:
                   trials.addData('roi.timesOn', roi.timesOn)
                   trials.addData('roi.timesOff', roi.timesOff)
                   # calculate and store dwell times i.e. the duration between look onsets and offsets
                   roi.dwellTime = 0.0
                   for i in range(len(roi.timesOn)):
                       roi.dwellTime += roi.timesOff[i] - roi.timesOn[i]
                   trials.addData('roi.dwellTime', roi.dwellTime)
                else:
                   trials.addData('roi.timesOn', "")
                   trials.addData('roi.timesOff', "")
                # the Routine "trial" was not non-slip safe, so reset the non-slip timer
                routineTimer.reset()
                # mark thisTrial as finished
                if hasattr(thisTrial, 'status'):
                    thisTrial.status = FINISHED
                # if awaiting a pause, pause now
                if trials.status == PAUSED:
                    thisExp.status = PAUSED
                    pauseExperiment(
                        thisExp=thisExp, 
                        win=win, 
                        timers=[globalClock], 
                    )
                    # once done pausing, restore running status
                    trials.status = STARTED
                thisExp.nextEntry()
                
            # completed nTrials repeats of 'trials'
            trials.status = FINISHED
            
            if thisSession is not None:
                # if running in a Session with a Liaison client, send data up to now
                thisSession.sendExperimentData()
            # mark thisCondition as finished
            if hasattr(thisCondition, 'status'):
                thisCondition.status = FINISHED
            # if awaiting a pause, pause now
            if conditions.status == PAUSED:
                thisExp.status = PAUSED
                pauseExperiment(
                    thisExp=thisExp, 
                    win=win, 
                    timers=[globalClock], 
                )
                # once done pausing, restore running status
                conditions.status = STARTED
            thisExp.nextEntry()
            
        # completed repeatCondN repeats of 'conditions'
        conditions.status = FINISHED
        
        if thisSession is not None:
            # if running in a Session with a Liaison client, send data up to now
            thisSession.sendExperimentData()
        # mark thisBlock as finished
        if hasattr(thisBlock, 'status'):
            thisBlock.status = FINISHED
        # if awaiting a pause, pause now
        if blocks.status == PAUSED:
            thisExp.status = PAUSED
            pauseExperiment(
                thisExp=thisExp, 
                win=win, 
                timers=[globalClock], 
            )
            # once done pausing, restore running status
            blocks.status = STARTED
    # completed repeatBlockN repeats of 'blocks'
    blocks.status = FINISHED
    
    
    # --- Prepare to start Routine "outro" ---
    # create an object to store info about Routine outro
    outro = data.Routine(
        name='outro',
        components=[outro_text],
    )
    outro.status = NOT_STARTED
    continueRoutine = True
    # update component parameters for each repeat
    outro_text.setText(task_texts['bye'])
    # store start times for outro
    outro.tStartRefresh = win.getFutureFlipTime(clock=globalClock)
    outro.tStart = globalClock.getTime(format='float')
    outro.status = STARTED
    outro.maxDuration = None
    # keep track of which components have finished
    outroComponents = outro.components
    for thisComponent in outro.components:
        thisComponent.tStart = None
        thisComponent.tStop = None
        thisComponent.tStartRefresh = None
        thisComponent.tStopRefresh = None
        if hasattr(thisComponent, 'status'):
            thisComponent.status = NOT_STARTED
    # reset timers
    t = 0
    _timeToFirstFrame = win.getFutureFlipTime(clock="now")
    frameN = -1
    
    # --- Run Routine "outro" ---
    thisExp.currentRoutine = outro
    outro.forceEnded = routineForceEnded = not continueRoutine
    while continueRoutine and routineTimer.getTime() < 4.0:
        # get current time
        t = routineTimer.getTime()
        tThisFlip = win.getFutureFlipTime(clock=routineTimer)
        tThisFlipGlobal = win.getFutureFlipTime(clock=None)
        frameN = frameN + 1  # number of completed frames (so 0 is the first frame)
        # update/draw components on each frame
        
        # *outro_text* updates
        
        # if outro_text is starting this frame...
        if outro_text.status == NOT_STARTED and tThisFlip >= 0.0-frameTolerance:
            # keep track of start time/frame for later
            outro_text.frameNStart = frameN  # exact frame index
            outro_text.tStart = t  # local t and not account for scr refresh
            outro_text.tStartRefresh = tThisFlipGlobal  # on global time
            win.timeOnFlip(outro_text, 'tStartRefresh')  # time at next scr refresh
            # update status
            outro_text.status = STARTED
            outro_text.setAutoDraw(True)
        
        # if outro_text is active this frame...
        if outro_text.status == STARTED:
            # update params
            pass
        
        # if outro_text is stopping this frame...
        if outro_text.status == STARTED:
            # is it time to stop? (based on global clock, using actual start)
            if tThisFlipGlobal > outro_text.tStartRefresh + 4-frameTolerance:
                # keep track of stop time/frame for later
                outro_text.tStop = t  # not accounting for scr refresh
                outro_text.tStopRefresh = tThisFlipGlobal  # on global time
                outro_text.frameNStop = frameN  # exact frame index
                # update status
                outro_text.status = FINISHED
                outro_text.setAutoDraw(False)
        
        # check for quit (typically the Esc key)
        if defaultKeyboard.getKeys(keyList=["escape"]):
            thisExp.status = FINISHED
        if thisExp.status == FINISHED or endExpNow:
            endExperiment(thisExp, win=win)
            return
        # pause experiment here if requested
        if thisExp.status == PAUSED:
            pauseExperiment(
                thisExp=thisExp, 
                win=win, 
                timers=[routineTimer, globalClock], 
                currentRoutine=outro,
            )
            # skip the frame we paused on
            continue
        
        # has a Component requested the Routine to end?
        if not continueRoutine:
            outro.forceEnded = routineForceEnded = True
        # has the Routine been forcibly ended?
        if outro.forceEnded or routineForceEnded:
            break
        # has every Component finished?
        continueRoutine = False
        for thisComponent in outro.components:
            if hasattr(thisComponent, "status") and thisComponent.status != FINISHED:
                continueRoutine = True
                break  # at least one component has not yet finished
        
        # refresh the screen
        if continueRoutine:  # don't flip if this routine is over or we'll get a blank screen
            win.flip()
    
    # --- Ending Routine "outro" ---
    for thisComponent in outro.components:
        if hasattr(thisComponent, "setAutoDraw"):
            thisComponent.setAutoDraw(False)
    # store stop times for outro
    outro.tStop = globalClock.getTime(format='float')
    outro.tStopRefresh = tThisFlipGlobal
    # using non-slip timing so subtract the expected duration of this Routine (unless ended on request)
    if outro.maxDurationReached:
        routineTimer.addTime(-outro.maxDuration)
    elif outro.forceEnded:
        routineTimer.reset()
    else:
        routineTimer.addTime(-4.000000)
    thisExp.nextEntry()
    
    # mark experiment as finished
    endExperiment(thisExp, win=win)
    # end 'rush' mode
    core.rush(enable=False)


def saveData(thisExp):
    """
    Save data from this experiment
    
    Parameters
    ==========
    thisExp : psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    """
    filename = thisExp.dataFileName
    # these shouldn't be strictly necessary (should auto-save)
    thisExp.saveAsWideText(filename + '.csv', delim='semicolon')
    thisExp.saveAsPickle(filename)


def endExperiment(thisExp, win=None):
    """
    End this experiment, performing final shut down operations.
    
    This function does NOT close the window or end the Python process - use `quit` for this.
    
    Parameters
    ==========
    thisExp : psychopy.data.ExperimentHandler
        Handler object for this experiment, contains the data to save and information about 
        where to save it to.
    win : psychopy.visual.Window
        Window for this experiment.
    """
    # stop any playback components
    if thisExp.currentRoutine is not None:
        for comp in thisExp.currentRoutine.getPlaybackComponents():
            comp.stop()
    if win is not None:
        # remove autodraw from all current components
        win.clearAutoDraw()
        # Flip one final time so any remaining win.callOnFlip() 
        # and win.timeOnFlip() tasks get executed
        win.flip()
    # return console logger level to WARNING
    logging.console.setLevel(logging.WARNING)
    # mark experiment handler as finished
    thisExp.status = FINISHED
    # run any 'at exit' functions
    for fcn in runAtExit:
        fcn()
    logging.flush()


def quit(thisExp, win=None, thisSession=None):
    """
    Fully quit, closing the window and ending the Python process.
    
    Parameters
    ==========
    win : psychopy.visual.Window
        Window to close.
    thisSession : psychopy.session.Session or None
        Handle of the Session object this experiment is being run from, if any.
    """
    thisExp.abort()  # or data files will save again on exit
    # make sure everything is closed down
    if win is not None:
        # Flip one final time so any remaining win.callOnFlip() 
        # and win.timeOnFlip() tasks get executed before quitting
        win.flip()
        win.close()
    logging.flush()
    if thisSession is not None:
        thisSession.stop()
    # terminate Python process
    core.quit()


# if running this experiment as a script...
if __name__ == '__main__':
    # call all functions in order
    expInfo = showExpInfoDlg(expInfo=expInfo)
    thisExp = setupData(expInfo=expInfo)
    logFile = setupLogging(filename=thisExp.dataFileName)
    win = setupWindow(expInfo=expInfo)
    setupDevices(expInfo=expInfo, thisExp=thisExp, win=win)
    run(
        expInfo=expInfo, 
        thisExp=thisExp, 
        win=win,
        globalClock='float'
    )
    saveData(thisExp=thisExp)
    quit(thisExp=thisExp, win=win)
