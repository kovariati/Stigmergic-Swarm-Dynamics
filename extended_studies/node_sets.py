"""Node sets used by the voltage-compliance metrics.

All energized phase nodes ("all nodes") and feeder nodes, which exclude the
substation nodes: the source bus and the substation regulator/switch terminals
whose voltages are set by the source voltage and the fixed regulator taps.
"""
SUBSTATION_BUSES = {
    'IEEE13': ('sourcebus', '650', 'rg60'),
    'IEEE33Bw': ('0',),
    'IEEE123': ('150', '150r', '149'),
}


def bus(node):
    return node.rsplit('.', 1)[0].lower()


def feeder_mask(feeder, nodes):
    """Boolean list: True for feeder nodes (substation nodes excluded)."""
    sub = SUBSTATION_BUSES[feeder]
    return [bus(str(n)) not in sub for n in nodes]
