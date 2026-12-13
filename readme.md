# Müller et al. (2003) split-attention task replication

This experiment replicates the task described in:

> Müller, M. M., Malinowski, P., Gruber, T., & Hillyard, S. A. (2003). Sustained division of the attentional spotlight. *Nature, 424*(6946), 309–312. [https://doi.org/10.1038/nature01812](https://doi.org/10.1038/nature01812)

## Experimental structure

The task is organized into blocks of 40 trials (12 in total). Blocks are presented in a pseudorandom order, constrained so that the same experimental condition is not presented in more than two consecutive blocks.

At the beginning of each block, the starting response hand is selected at random. The response hand is switched halfway through the block, after trial 20. An instruction screen is presented before each block and again immediately before the halfway hand switch. The screen specifies:

- the locations to be attended (e.g., locations 1 and 3);
- the response hand to be used;

The main experimental blocks contain neither target-pair tones nor correct-response feedback. Participants are informed of this before the experiment begins, so the auditory-assistance status is not repeated on the block instruction screens.

During practice blocks, the screen additionally specifies:

- whether a tone indicating the presence of a target pair will be presented;
- whether correct-response feedback will be provided; and
- the number of slowed-down trials at the beginning of the block.

> **Note:** Because the condition file (conditions.xlsx) contains exactly one row per experimental condition, a full random shuffle of that file on each repeat is sufficient to guarantee that the same condition is never presented in more than two consecutive blocks (the only point where a repeat could occur is across the boundary between two shuffles). If additional rows or duplicate conditions are ever added to conditions.xlsx, this guarantee no longer holds automatically and an explicit consecutive-repeat check would need to be added to the block-ordering code.

> **macOS note:** Rush mode may not be available on macOS. It can be disabled from Experiment Settings (see ratchet icon from the menue).

## Practice in the experimental session

The experimental session begins with a brief practice phase consisting of four blocks of 10 trials (40 practice trials in total). The response hand is switched halfway through each block, after trial 5.

Auditory assistance is reduced halfway through each of the first three practice blocks:

- During trials 1–5, a lower tone indicates the presence of a target pair, while a higher tone provides feedback following a correct response.
- During trials 6–10, the target-pair tone is removed and only correct-response feedback is provided.

The fourth and final practice block contains no target-pair tones or correct-response feedback, allowing participants to practise under the same auditory conditions as in the main experimental blocks.

## Training session

A separate training session can be run by setting `trainingSession` to `1` in the Experiment Info dialog. The session lasts approximately one hour and should be completed on the same day as the main experiment, without EEG recording (`EEG = 0`).

The training session consists of 12 blocks. The first eight blocks include auditory assistance, which is reduced halfway through each block:

- During trials 1–20, a lower tone indicates the presence of a target pair, while a higher tone provides feedback following a correct response.
- During trials 21–40, the target-pair tone is removed and only correct-response feedback is provided.

The first eight blocks also begin with five slowed-down trials. During these trials, each stimulus is presented for approximately 550 ms instead of approximately 183.3 ms. This extends the total trial duration from approximately 3.1 s to 9.3 s. Thus, the training session contains 40 slowed-down trials in total.

The final four blocks, comprising the last third of the training session, are intended to familiarize participants with the conditions of the main experiment. These blocks use the original stimulus timing and contain no target-pair tones, correct-response feedback, or slowed-down trials.

## Experiment setup

### Monitor configuration

- Configure the monitor settings in PsychoPy to match the required screen size, viewing distance, and resolution. Click the monitor icon to adjust these settings. By default, the experiment uses the monitor profile named `spotlight`.
- To create a monitor profile, click the monitor icon and select **New**. To use an existing profile saved under another name, open **Experiment Settings (ratchet icon) > Screen > Monitor** and select it.
- Set the monitor refresh rate to either 60, 120, 180, 240 Hz and select the corresponding `refreshRate` value in the Experiment Info dialog before starting the experiment.

### Session and EEG configuration

- For the main EEG session, set `trainingSession` to `0` and `EEG` to `1`.
- For the separate training session, set `trainingSession` to `1` and `EEG` to `0`.
- Verify the EEG port address before recording. The default can be changed in the Experiment Info settings.
- Change the port address (the default can be modified in the Experiment info settings)

> **Note:** `EEG` is set to `0` by default. This default can be changed by reordering the choices in the Experiment Info settings.

### Light sensor and optical triggers

To enable optical triggers, set `lightTrig` to `1` in the Experiment Info dialog. Set it to `0` to disable them. Optical triggers can be used independently of or simultaneously with parallel-port triggers (`EEG`).

Place the light sensor over the white patch at the **bottom-left edge of the screen**, approximately 6% of the screen width from the left. Cover the patch so that the participant cannot see it. Record the sensor signal alongside the EEG.

To verify that the sensor is working correctly, leave the second instruction screen open for at least 2 seconds and check that the recorded signal changes and returns to baseline.

The patch lights up at the onset of the first stimulus presentation of each experimental trial. Pulse duration identifies the attended locations. No trial pulses are presented during practice or training. Target pairs and participant responses do not produce separate optical triggers.

**Trial and instruction pulse durations are hard-coded in frames.** Consequently, their duration in milliseconds depends on the monitor refresh rate. For example, 12 frames correspond to 50 ms at 240 Hz and 200 ms at 60 Hz.

| Marker | Duration (frames) | Duration at 240 Hz (ms) |
| --- | ---: | ---: |
| `1+2` | 12 | 50 |
| `1+3` | 36 | 150 |
| `2+4` | 60 | 250 |
| `3+4` | 84 | 350 |
| Instruction check | 102 | 425 |

#### EOG calibration triggers

When both `eogCalib` and `lightTrig` are enabled, an optical trigger is presented at the beginning of the sampling period for each calibration point. The central fixation point is presented first, followed by the remaining locations in randomized order.

EOG calibration trigger durations are automatically adjusted according to the selected `refreshRate` to maintain the following nominal durations across monitors.

| Horizontal position (degrees) | Duration (ms) |
| ---: | ---: |
| −8° | 500 |
| −3° | 600 |
| −1° | 700 |
| 0° | 800 |
| +1° | 900 |
| +3° | 1,000 |
| +8° | 1,100 |

**Note:** At 60 and 120 Hz, some calibration and experimental trial pulses have identical durations. Calibration periods should therefore be identified separately before decoding experimental triggers.

Before data collection, verify the recorded pulse durations using the intended monitor refresh rate and recording equipment. Check that the decoded sequence of experimental conditions corresponds to the `attendCond` column in the PsychoPy CSV file.

### Audio configuration

By default, the experiment does not specify a particular audio output device, allowing it to be used on different computers without modifying the experimental code.

1. Open the PsychoPy Device Manager using the speaker icon in the top toolbar. Ensure that the appropriate audio output device is available. Keep the latency mode set to **Shared low-latency (recommended)**.
2. Open the `setup` routine, select the `define_vars` code component, and go to the **Begin Experiment** tab.
3. Ensure that both `index` and `name` are set to `None` in the `deviceManager.addDevice(...)` call, as shown below:

   ```python
   deviceManager.addDevice(
       deviceName='Speaker',
       index=None, # Specify manually only if needed
       name=None, # Specify manually only if needed
       deviceClass='psychopy.hardware.speaker.SpeakerDevice',
       resample=True,
       latencyClass=1,
   )
   ```

4. Before beginning practice or data collection, verify that both the lower target-pair tone and the higher correct-response tone are played through the intended output device. Repeat this check whenever the experiment is moved to another computer or a different audio device is used.

**Troubleshooting:** If PsychoPy fails to initialise the audio device or the tones are played through an unintended output device, check the audio settings in PsychoPy preferences and the Device Manager. If necessary, manually specify the device index and exact device name in the code above. Note that device indices and names may change after audio devices or drivers are added, removed, or reconfigured.

### Eye-tracking setup

Support for physical eye trackers is provided through device-specific PsychoPy plugins and may not be included in the default installation. The following steps apply to a Tobii eye tracker. For another supported tracker, such as Gazepoint, install and select the corresponding plugin instead.

1. Ensure that the required Tobii software and drivers are installed, and verify that the tracker is detected independently of PsychoPy.
2. In PsychoPy, open **Tools > Plugin/packages manager...**
3. Select the **Plugins** tab, search for **Tobii Eyetracker Support**, and install `psychopy-eyetracker-tobii`.
4. **Restart PsychoPy after installing the plugin.**
5. Open **Experiment Settings (ratchet icon) > Eyetracking** and select **Tobii Technology** from the **Eyetracker device** menu. Configure the appropriate tracker model and any additional device-specific settings.
6. Open **Experiment Settings > Data** and enable **Save hdf5 file** to store the eye-tracking data.
7. Set `eyeTracker` to `1` in the Experiment Info dialog when eye tracking is used. Set it to `0` for runs without eye tracking.

If the relevant plugin is not installed, the **Eyetracker device** menu may contain only **None** and **MouseGaze**. The physical eye-tracker option should become available after the plugin has been installed and PsychoPy has been restarted.

Installing `psychopy-eyetracker-tobii` should also install its required `tobii_research` dependency automatically. The plugin is loaded when PsychoPy restarts. The HDF5 option is intended for complex data such as eye-tracking recordings.

For additional information, see PsychoPy's [eye-tracking documentation](https://psychopy.org/hardware/eyeTracking.html) and the [`psychopy-eyetracker-tobii` plugin documentation](https://github.com/psychopy/psychopy-eyetracker-tobii).

### Visual-angle verification

For debugging and visual-angle checks, temporarily set the viewing distance to 57 cm. At this distance, 1° of visual angle corresponds to approximately 1 cm for small objects, allowing on-screen dimensions to be measured directly. The scaled boxes used in the current experiment should measure approximately 4.1 × 5.3 cm on the screen. 

> **Note:** The stimulus-box dimensions from the original experiment, 2.5° × 3.2°, are retained in the code as the base dimensions. In the current implementation, both dimensions are intentionally multiplied by the scaling factor `k2 = 1.65` (`boxSize = (2.5 * k2, 3.2 * k2)`) to make the targets easier to detect. The boxes presented in the experiment therefore subtend 4.125° × 5.28°. With this setting, pilot participants achieved a target detection rate (TDR) of approximately 70%, compared with approximately 81% in the original experiment.



## Adding and managing translations

This experiment supports multiple languages through external translation files in the `translations/` directory. Each language requires two translation files: one for the main experiment and one for the separate training session.

| Session | `trainingSession` | Filename |
| --- | --- | --- |
| Main experiment | `0` | `translation_<LANGUAGE_CODE>.xlsx` |
| Training session | `1` | `translation_training_<LANGUAGE_CODE>.xlsx` |

For example, the English files are `translation_eng.xlsx` and `translation_training_eng.xlsx`; the Estonian files are `translation_est.xlsx` and `translation_training_est.xlsx`.

To add a language:

1. Create two `.xlsx` files in the `translations/` directory, following the formats of the corresponding existing files.
2. Name the main-session file `translation_<LANGUAGE_CODE>.xlsx` and the training-session file `translation_training_<LANGUAGE_CODE>.xlsx`, replacing `<LANGUAGE_CODE>` with the same short, clear identifier in both filenames (e.g., `translation_fr.xlsx` and `translation_training_fr.xlsx` for French).
3. Ensure that both files include the following columns:
   - `key` for the reference terms;
   - `translated_message` for the corresponding translations.
4. Add the language code to the choices for `translation` in the Experiment Info settings.
5. Select the language from the Experiment Info dialog when starting the experiment.

The experiment selects the translation file according to the value of `trainingSession`: when it is `0`, the experiment loads `translation_<LANGUAGE_CODE>.xlsx`; when it is `1`, it loads `translation_training_<LANGUAGE_CODE>.xlsx`.

## Test-run mode

- When `testRun` is set to `1` in the Experiment Info dialog, the experiment simulates keyboard responses. Dummy responses are triggered at predetermined reaction times from the `RTs` list, allowing the experimental flow to be tested without manual keypresses.
- Instructions in test-run mode are presented only briefly and continue automatically after the allotted time.

## Data files and variables

The experiment produces several output files per run. The primary file used for analysis is the `.csv` file, although the same information and additional metadata are also stored in the `.psydat` file. The `.log` file is a plain-text chronological record of events during the run, including stimulus presentation, timing information, and warnings.

The `.csv` file contains, among others, the following key columns:

| Column | Description |
| --- | --- |
| `attendCond` | Experimental condition |
| `isTraining` | Whether the trial belongs to the training phase (`1` = training) |
| `targetPair` | Whether a target was present (`TRUE` or `FALSE`) |
| `accuracy` | Response accuracy |
| `RT` | Response classification and reaction time |

For non-training performance, the target detection rate (TDR) can be computed from trials for which `isTraining == 0` and `targetPair == TRUE`, using the `accuracy` column.

The `RT` column encodes response outcomes as follows:

| `RT` value | Meaning |
| --- | --- |
| Decimal value | Hit; the value is the reaction time |
| `"miss"` | Miss; counted as an incorrect response |
| `"false alarm"` | False alarm; counted as an incorrect response |

False alarms are not included in the TDR because the TDR is calculated only from trials in which a target was present (`targetPair == TRUE`).

## Software and citation

This experiment was created using PsychoPy Builder v2026.1.1.

> Peirce, J. W., Gray, J. R., Simpson, S., MacAskill, M., Höchenberger, R., Sogo, H., Kastman, E., & Lindeløv, J. K. (2019). PsychoPy2: Experiments in behavior made easy. *Behavior Research Methods, 51*, 195–203. [https://doi.org/10.3758/s13428-018-01193-y](https://doi.org/10.3758/s13428-018-01193-y)