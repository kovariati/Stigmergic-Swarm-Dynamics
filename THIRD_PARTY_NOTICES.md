# Third-party notices

Project-specific licensing information is withheld for review; see `REUSE_POLICY.md`. The three feeder models below are included so that the OpenDSS simulations can be run; they remain subject to the terms of their sources.

| File | Source | Terms |
|---|---|---|
| `campaigns/plant_model/network_assets/IEEE13Nodeckt.dss` | IEEE 13-node test case as distributed with OpenDSS (Electric Power Research Institute) | OpenDSS licence, reproduced below |
| `campaigns/plant_model/network_assets/IEEE123.dss` | IEEE 123-bus test case as distributed with OpenDSS (Electric Power Research Institute) | OpenDSS licence, reproduced below |
| `campaigns/plant_model/network_assets/IEEE33Bw.dss` | Written by the authors from the parameters of pandapower's `case33bw()` | pandapower licence, reproduced below for attribution |

The IEEE 13- and 123-node feeder data are published by the Distribution Test Feeder Working Group of the IEEE PES Distribution System Analysis Subcommittee. The 33-bus data originate from Baran and Wu (1989), DOI 10.1109/61.25627; pandapower's power-system test cases were converted from PYPOWER or MATPOWER case files. `FEEDER_PROVENANCE.md` lists the differences between the supplied files and their sources. The OpenDSS solver (DSS-Extensions) is not redistributed; it is installed from PyPI (`requirements.txt`).

## OpenDSS licence

Text of `OPENDSS_LICENSE` in the DSS-Extensions DSS C-API repository (https://github.com/dss-extensions/dss_capi):

```
* Copyright (c) 2008-2024, Electric Power Research Institute, Inc.
* All rights reserved.
*
* Redistribution and use in source and binary forms, with or without
* modification, are permitted provided that the following conditions are met:
*     * Redistributions of source code must retain the above copyright
*       notice, this list of conditions and the following disclaimer.
*     * Redistributions in binary form must reproduce the above copyright
*       notice, this list of conditions and the following disclaimer in the
*       documentation and/or other materials provided with the distribution.
*     * Neither the name of the Electric Power Research Institute, Inc., nor
*       the names of its contributors may be used to endorse or promote 
*       products derived from this software without specific prior written 
*       permission.
*
* THIS SOFTWARE IS PROVIDED BY Electric Power Research Institute, Inc., "AS IS"
* AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE 
* IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
* DISCLAIMED. IN NO EVENT SHALL Electric Power Research Institute, Inc., BE 
* LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR 
* CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF 
* SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS 
* INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN 
* CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) 
* ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE 
* POSSIBILITY OF SUCH DAMAGE.
```

## pandapower licence

Text of `LICENSE` in the pandapower repository (https://github.com/e2nIEE/pandapower):

```
BSD 3-Clause License

Copyright (c)
    2016-2026 University of Kassel
    2016-2026 Fraunhofer Institute for Energy Economics
    2016-2026 Energy System Technology (IEE) Kassel
    2016-2026 individual contributors (see AUTHORS file for details)
    All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted
provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions
and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of
conditions and the following disclaimer in the documentation and/or other materials provided
with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to
endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY
WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
