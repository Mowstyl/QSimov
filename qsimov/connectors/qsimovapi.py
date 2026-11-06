'''
QSimov: A Quantum Computing Toolkit.
Copyright (C) 2017  Hernán Indíbil de la Cruz Calvo

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
'''

"""Module that executes a circuit using Doki (QSimov core).

This module provides functions that execute a given set of quantum gates
on a given quantum system, using Doki (the QSimov core written in C) to
perform the simulation.
"""
import numpy as np
from qsimov.structures.qstructure import QStructure, _get_op_data
from qsimov.structures.qdesign import QDesign


classical_ops = {"SET": (1, 0), "RESET": (1, 0), "NOT": (1, 1),
                 "AND": (2, 1), "OR": (2, 1), "XOR": (2, 1),
                 "NAND": (2, 1), "NOR": (2, 1), "NXOR": (2, 1),
                 "LEFT_SHIFT": (None, 0), "RIGHT_SHIFT": (None, 0),
                 "LEFT_ROTATE": (None, 0), "RIGHT_ROTATE": (None, 0)}


def _check_classical(classical_reg, c_controls, c_anticontrols):
    for k in c_controls:
        if classical_reg[k] is None:
            raise ValueError("Undefined value for classic " +
                             f"control bit {k}.")
    for k in c_anticontrols:
        if classical_reg[k] is None:
            raise ValueError("Undefined value for classic " +
                             f"anticontrol bit {k}.")
    return (all(classical_reg[k] for k in c_controls) and
            not any(classical_reg[k] for k in c_anticontrols))


def to_lines(qdesign):
    pass


def apply_design(qdesign: QDesign, qstruct: QStructure, classical_reg, targets=None,
                 c_targets=None, controls=None, anticontrols=None,
                 c_controls=None, c_anticontrols=None,
                 random_generator=np.random.rand, num_threads=-1,
                 shots=1, return_struct=False):
    """Apply specified gate to specified qubit with specified controls.

    Positional arguments:
        qstruct: QRegistry or QSystem affected by this gate
    Keyworded arguments:
        targets: id or list of ids of the qubits the gate will target
        controls: id or set of ids of the qubit that will act as controls
        anticontrols: id or set of ids of the qubit that will act as
                     anticontrols
        num_threads: number of threads to use
    """
    num_qubits = qstruct.get_num_qubits()
    num_bits = qdesign.get_num_bits()
    op_data = _get_op_data(num_qubits, num_bits, None,
                           targets, c_targets, None,
                           controls, anticontrols, c_controls, c_anticontrols,
                           empty=True)
    targets = op_data["targets"]
    c_targets = op_data["c_targets"]
    controls = op_data["controls"]
    anticontrols = op_data["anticontrols"]
    c_controls = op_data["c_controls"]
    c_anticontrols = op_data["c_anticontrols"]
    num_targets = qdesign.get_num_qubits()
    if len(targets) == 0:  # By default we use the least significant qubits
        targets = [i for i in range(num_targets)]
    elif len(targets) == 1:  # If only one id specified, we take the next ids
        targets = [i for i in range(targets[0], targets[0] + num_targets)]
    if len(c_targets) == 0:  # By default we use the least significant qubits
        c_targets = [i for i in range(num_bits)]
    elif len(c_targets) == 1:  # If only one id specified, we take the next ids
        c_targets = [i for i in range(c_targets[0], c_targets[0] + num_bits)]
    if len(targets) != num_targets:
        raise ValueError(f"Specified gate is for {num_targets} qubits." +
                         f" {len(targets)} qubit ids given")
    for k in c_controls:
        if (k not in classical_reg):
            raise ValueError("Undefined value for classic " +
                             f"control bit {k}.")
    for k in c_anticontrols:
        if (k not in classical_reg):
            raise ValueError("Undefined value for classic " +
                             f"anticontrol bit {k}.")
    if not _check_classical(classical_reg, c_controls, c_anticontrols):
        if return_struct:
            return [(qstruct, classical_reg)]
        return [classical_reg]
    aux = None
    exception = None
    first_measure = 0
    pre_measure_sys = qstruct.clone()
    has_measured = False
    results = []
    ops = qdesign.get_operations(flatten=True)
    for i in range(shots):
        new_struct = pre_measure_sys
        new_classical = classical_reg[:]
        try:
            for i in range(first_measure, len(ops)):
                gate_data = ops[i]
                if gate_data == "BARRIER":
                    continue
                curr_c_controls = {c_targets[i] for i in gate_data["c_controls"]}
                curr_c_acontrols = {c_targets[i]
                                    for i in gate_data["c_anticontrols"]}
                if not _check_classical(new_classical,
                                        curr_c_controls, curr_c_acontrols):
                    continue
                if gate_data == "END":
                    break
                gate = gate_data["gate"]
                curr_outputs = [c_targets[i] for i in gate_data["outputs"]]
                curr_c_targets = [c_targets[i] for i in gate_data["c_targets"]]
                if gate_data["is_classic"]:
                    num_targets, num_outputs = classical_ops[gate]
                    if num_targets is not None and num_targets != len(curr_c_targets):
                        raise ValueError(f"Gate {gate} needs {num_targets} classic targets")
                    if num_outputs != len(curr_outputs):
                        raise ValueError(f"Gate {gate} needs {num_outputs} outputs")
                    if gate == "SET":
                        new_classical[curr_c_targets[0]] = True
                    elif gate == "RESET":
                        new_classical[curr_c_targets[0]] = False
                    elif gate == "NOT":
                        new_classical[curr_outputs[0]] = not new_classical[curr_c_targets[0]]
                    elif gate == "AND":
                        new_classical[curr_outputs[0]] = new_classical[curr_c_targets[0]] and new_classical[curr_c_targets[1]]
                    elif gate == "OR":
                        new_classical[curr_outputs[0]] = new_classical[curr_c_targets[0]] or new_classical[curr_c_targets[1]]
                    elif gate == "XOR":
                        new_classical[curr_outputs[0]] = new_classical[curr_c_targets[0]] != new_classical[curr_c_targets[1]]
                    elif gate == "NAND":
                        new_classical[curr_outputs[0]] = not (new_classical[curr_c_targets[0]] and new_classical[curr_c_targets[1]])
                    elif gate == "NOR":
                        new_classical[curr_outputs[0]] = not (new_classical[curr_c_targets[0]] or new_classical[curr_c_targets[1]])
                    elif gate == "NXOR":
                        new_classical[curr_outputs[0]] = new_classical[curr_c_targets[0]] == new_classical[curr_c_targets[1]]
                    elif gate == "LEFT_SHIFT" or gate == "LEFT_ROTATE":
                        overflow = new_classical[curr_c_targets[-1]]
                        tot = len(c_targets)
                        for i in range(1, len(curr_c_targets)):
                            new_classical[curr_c_targets[tot - i]] = new_classical[curr_c_targets[tot - i - 1]]
                        if gate == "LEFT_SHIFT":
                            new_classical[curr_c_targets[0]] = False
                        else:
                            new_classical[curr_c_targets[0]] = overflow
                    elif gate == "RIGHT_SHIFT" or gate == "RIGHT_ROTATE":
                        overflow = new_classical[curr_c_targets[0]]
                        tot = len(c_targets)
                        for i in range(0, len(curr_c_targets) - 1):
                            new_classical[curr_c_targets[i]] = new_classical[curr_c_targets[i + 1]]
                        if gate == "RIGHT_SHIFT":
                            new_classical[curr_c_targets[-1]] = False
                        else:
                            new_classical[curr_c_targets[-1]] = overflow
                    continue
                aux = new_struct
                curr_targets = [targets[i] for i in gate_data["targets"]]
                curr_controls = {targets[i] for i in gate_data["controls"]}
                curr_controls = curr_controls.union(controls)
                curr_anticontrols = {targets[i]
                                     for i in gate_data["anticontrols"]}
                curr_anticontrols = curr_anticontrols.union(anticontrols)
                # print(gate_data)
                # print(c_targets)
                if gate == "MEASURE":
                    if not has_measured:
                        first_measure = i
                        del pre_measure_sys
                        pre_measure_sys = aux
                        has_measured = True
                    new_struct, m = aux.measure(curr_targets,
                                                random_generator=random_generator)
                    for i in range(len(curr_outputs)):
                        new_classical[curr_outputs[i]] = m[curr_targets[i]]
                else:
                    new_struct = aux.apply_gate(gate,
                                                targets=curr_targets,
                                                controls=curr_controls,
                                                anticontrols=curr_anticontrols,
                                                num_threads=num_threads)
                if aux is not qstruct:
                    del aux
                    aux = None
        except Exception as ex:
            exception = ex
            if aux is not None and aux is not qstruct:
                del aux
            if new_struct is not None:
                del new_struct
        if exception is not None:
            raise exception
        if return_struct:
            results.append([new_struct, new_classical])
        else:
            results.append(new_classical)
    del pre_measure_sys
    return results


def execute(qcircuit, random_generator=np.random.rand, num_threads=-1,
            use_system=True, return_struct=False, core=None,
            shots=1):
    """Execute the gates in lines on a qsystem.

    Gets repeated the specified number of shots.
    Returns the result of each shot.
    """
    from qsimov.structures.qsystem import QSystem
    from qsimov.structures.qregistry import QRegistry
    num_qubits = qcircuit.get_num_qubits()
    num_bits = qcircuit.get_num_bits()
    num_ancilla = len(qcircuit.ancilla)
    if core is None or core.upper() == "CPU":
        import doki
    elif core.upper() == "GPU":
        import doki_gpu as doki
    elif core.upper() == "MPI":
        import doki_mpi as doki
    elif core.upper() == "SDOKI":
        import qsimov.cores.sdoki as doki
    elif isinstance(core, str):
        raise ValueError("Unknown Doki core. Valid values: CPU, GPU, MPI or SDOKI")
    else:
        doki = core
    this_struct = QSystem
    if not use_system:
        this_struct = QRegistry
    old_sys = this_struct(num_qubits, doki=doki)
    for i in range(len(qcircuit.ancilla)):
        if qcircuit.ancilla[i] == 1:
            aux = old_sys.apply_gate("X", targets=num_qubits-num_ancilla+i)
            del old_sys
            old_sys = aux
    classical_reg = [False for i in range(num_bits)]
    results = apply_design(qcircuit, old_sys, classical_reg,
                           targets=[i for i in range(num_qubits)],
                           c_targets=[i for i in range(num_bits)],
                           random_generator=random_generator,
                           num_threads=num_threads, shots=shots,
                           return_struct=return_struct)
    del old_sys
    return results
