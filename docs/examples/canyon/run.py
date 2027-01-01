"""Shade and sunshine on a river in a canyon, and on the plateau beside it.

    python run.py path/to/libterrainradiation-component.so
"""
import json
import sys
from pathlib import Path

import numpy as np
from hydrocouple.core import ArgumentInputType, ComponentStatus
from hydrocouple.loader import load

HERE = Path(__file__).parent
SETTINGS = {
    "terrain": [str(HERE / "canyon.asc")],
    "targets": [str(HERE / "reaches.csv")],
    "start_time": ["2001-09-15 05:00"],
    "end_time": ["2001-09-15 19:00"],
    "time_step": [3600],
    "utc_offset": [-7],
}


def check(component):
    """Stop with the component's own words if something is wrong."""
    if component.status in (ComponentStatus.Invalid, ComponentStatus.Failed):
        sys.exit("\n".join(error.message for error in component.errors()))


def values(output):
    """The output's values at the component's time, one per reach."""
    buffer = np.empty(output.shape)
    ok, message = output.get_values_into(buffer, [0], output.shape)
    if not ok:
        sys.exit(message)
    return buffer


component, info, library = load(sys.argv[1])
arguments = {argument.id: argument for argument in component.arguments}
for name, setting in SETTINGS.items():
    ok, message = arguments[name].initialize(json.dumps({"values": setting}), ArgumentInputType.JSON)
    if not ok:
        sys.exit(f"{name}: {message}")

component.initialize()
check(component)
component.validate()
check(component)
component.prepare()
check(component)

outputs = {output.id: output for output in component.outputs}
print("hour   sun, degrees   canyon: shade, shortwave   plateau: shade, shortwave")
hour = 5
while component.status != ComponentStatus.Done:
    component.update()
    check(component)
    hour += 1
    sun = values(outputs["solar_elevation"])
    shade = values(outputs["shade_factor"])
    light = values(outputs["shortwave_factor"])
    if sun[0] > 0:
        print(f"{hour:4}   {sun[0]:12.1f}   {shade[0]:13.2f}   {light[0]:9.2f}"
              f"   {shade[1]:14.2f}   {light[1]:9.2f}")
component.finish()
