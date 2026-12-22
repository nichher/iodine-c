# How the frames are read, and what was tested

- **No arc lamps.** The iodine lines of each frame give the starting wavelengths. They scatter by 0.12 pixels; the fit finds the wavelengths of every piece again.
- **Does the star disturb that?** Simulated 55 Cnc (many lines), star moved by -30 to +30 km/s (`scripts/v3/identify_checks.py`): the scale moves by 0.057 px
  (average of the orders) and up to 0.19 px in one order. The aim was 0.05, so it is missed slightly. Effect on real nights of 55 Cnc
  (`scripts/v3/start_sensitivity.py`): 0.17 to 0.35 m/s scatter, at most 0.66 m/s, from pieces that settle on another solution.
- **One wrong order cannot hide:** each order is checked against the iodine lines on its own. An order without iodine lines in the test was found.
- **Blue and red detectors** use the shift of the green one. Errors of up to 4 px there change the S index by less than 0.05% and H-alpha by less than 0.03%
  (`scripts/v3/activity_wave_error.py`), because the bands are centred on the lines themselves.
- **Pixel flats** are shared between nights up to 120 days apart. This matters: HD 9407, 15 nights, same frames, flats of other nights inside that limit:
  velocities change by 1.35 m/s rms, at most 2.62 m/s (`scripts/v3/against_frozen.py`). One star only. Which flat is used depends on what the cache holds;
  its date is in `nights/*.done`.
- **Other detector layouts,** gain settings and binnings are refused with a message.
- **The number of jobs does not change the numbers:** flats are chosen first, in the order of the dates.
