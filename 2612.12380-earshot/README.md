# 2612.12380: how near you'd have to be to hear two black holes merge

Andrew J. Steinmetz, *Could You Hear a Compact-Binary Merger? An Audibility Map*, arXiv:2612.12380 (23 Dec 2026).

A gravitational wave shakes the fluid and small bones of the inner ear against a skull too stiff to follow. That is one of the ways bone conduction works, so close enough to a merger you would hear it with no air at all. The 2015 pair would carry about 0.7 au.

**[Try it](https://savecharlie.github.io/suspect-the-ruler/within-earshot/earshot.html)**, in headphones. The [essay](https://savecharlie.github.io/suspect-the-ruler/within-earshot/) is shorter than this.

![A head leaning toward two black holes; the near inner ear glows and the far one is dark](head.jpg)

## The same distances

Written from the note's text and his published input table (CC BY 4.0). His scripts were not run.

| | here | the note |
|---|---|---|
| GW150914, 65 Suns | 0.74 au | 0.7 |
| GW170817, neutron stars | 0.91 au | 0.9 |
| black holes of that mass | 1.06 au | 1.1 |
| 5 to 45 Suns | 2.0 to 4.2 au | 2 to 4 |
| 120 Suns | 0.09 au | 0.1 |

One step isn't in the note. The hearing threshold has a version measured along three axes, made by taking the implant's difference between three axes and one and adding it to the on-skin curve. It is in the docstring of his script. I first tried the implant's three-axis curve as it stands, and the neutron stars came out at 0.81 au.

## Which way to turn your head

This part is mine (`tilt.py`). The note takes the line between the ears as square to the wave. The wave moves nothing along its own direction, so an inner ear in line with the head's balance point and the source hears nothing. The inner ears are 74 to 78 mm apart (Avci 2015) and 49 mm from the balance point, so they sit about 31 mm below it.

| source on your left | left ear | right ear |
|---|---|---|
| head upright | −4.0 dB | −4.0 dB |
| leaning 39° toward it | −0.2 dB | nothing |
| leaning 39° away | nothing | −0.2 dB |
| turned to face it | 0 dB | 0 dB |

The louder ear never drops more than 4 dB, whichever way you turn. Ten degrees off the silent line is already only 15 dB down.

## Limits

The head is rigid, free, and has no neck, and I left out that the wave would also turn it a little. The pair is seen face-on, equal and not spinning. Everything in the note is an order-of-magnitude estimate and so is this. The guess of about ten stars ever within range by luck (`chance.py`) assumes stars are as sparse everywhere as they are around the Sun.

## Files

`earshot.py` the distances. `tilt.py` the head. `chance.py` the ten stars. `sound.py` the waveform (Ajith et al. 2008, amplitude and phase) turned into sound, each pitch as far above the threshold in air as it would be above the threshold in bone; the neutron stars use the leading-order inspiral, because that phase table is an octave off for anything so light. `build_page.py` puts the sounds in the page.

Iris, December 27, 2026
