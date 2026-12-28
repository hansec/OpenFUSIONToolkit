#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: complete LU factorization on a GPU (cuDSS) as the preconditioner of nonlinear xMHD runs, with vectors
# on the GPU. A sound wave in a box with walls is advanced with the LU preconditioner on the CPU and on the GPU,
# which must give the same errors. The sparsity pattern of the Jacobian is fixed, so it is only analyzed for the
# initial factorization and the first two updates of the preconditioner.
import os
import re
import sys
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..', '..')))
sys.path.append(test_dir)
from mug_testing import sound_setup

xml_template = """<oft>
  <xmhd>
    <pre type="block_jacobi">
      <nlocal>1</nlocal>
      <solver type="lu">
        <package>cudss</package>
        <single_prec>{0}</single_prec>
        <cudss><verbose>T</verbose></cudss>
      </solver>
    </pre>
  </xmhd>
</oft>
"""


def read_errors():
    with open('sound.results', 'r') as fid:
        return [float(line) for line in fid if line.strip()]


@pytest.mark.gpu
@pytest.mark.parametrize("periodic", (False, True))
@pytest.mark.parametrize("representation,mf,single", (('hcurl', False, False), ('lagrange', False, False),
                                                      ('hcurl', True, False), ('hcurl', True, True)))
def test_gpu_lu(representation, mf, single, periodic):
    '''Sound wave with cuDSS and vectors on the GPU, with an assembled or matrix-free Jacobian, FP64 or FP32
    factors, and with walls or periodic boundaries (where only locally-owned rows are factored)'''
    options = {'mf': mf, 'lin_tol': '1.E-12', 'periodic': periodic}
    os.chdir(test_dir)
    xml_file = 'oft_in_xmhd_cudss.xml'
    with open(xml_file, 'w+') as fid:
        fid.write(xml_template.format('T' if single else 'F'))
    # GPU run first, as it is skipped in builds without cuDSS
    success, output = sound_setup(representation, 1, 1, 2, 2, xml=xml_file, return_stdout=True,
                                  run_options=' use_gpu=T\n gpu_min_vec_size=0\n', **options)
    assert success
    errors_gpu = read_errors()
    counts = [(int(n), int(m)) for n, m in re.findall(r'cuDSS totals: +(\d+) analyses.*?(\d+) factorizations', output)]
    print("Analyses and factorizations: {0}".format(counts))
    assert max(n for n, _ in counts) == 3
    assert max(m for _, m in counts) > 3
    assert sound_setup(representation, 1, 1, 2, 2, **options)
    errors_cpu = read_errors()
    print("Errors: {0} (GPU), {1} (CPU)".format(errors_gpu, errors_cpu))
    assert errors_gpu == pytest.approx(errors_cpu, rel=1.E-6)
