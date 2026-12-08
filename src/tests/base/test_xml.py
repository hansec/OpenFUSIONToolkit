import os
import sys
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT

# Basic template for input file
oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 nparts=2
/

&test_io_options
 test_id={0}
 parse_mode={1}
/
"""

# XML parse modes in test_xml.F90
PARSE_SERIAL = 0  # xml_parsefile on each task
PARSE_BCAST = 1  # oft_xml_parsefile_bcast (read on rank 0, broadcast)
PARSE_INIT = 2  # document loaded by oft_init from the command line (also collective)


# Common setup function and process handling
def io_setup(test_id, parse_mode=PARSE_SERIAL, nproc=1, xml_file='test_file.xml', expect_abort=None):
    os.chdir(test_dir)
    with open('oft.in','w+') as fid:
        fid.write(oft_in_template.format(test_id, parse_mode))
    command = "./test_xml"
    if parse_mode == PARSE_INIT:
        command += " oft.in {0}".format(xml_file)
    return run_OFT(command, nproc, 60, expect_abort=expect_abort)


# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("parse_mode", (PARSE_SERIAL, PARSE_BCAST, PARSE_INIT))
@pytest.mark.parametrize("test_id", (1,2,3,4))
def test_base(test_id, parse_mode):
    """Serial XML parsing and content/attribute extraction, for each way of loading the document."""
    assert io_setup(test_id, parse_mode)


@pytest.mark.coverage
@pytest.mark.parametrize("nproc", (1, pytest.param(2, marks=pytest.mark.mpi)))
def test_read_ifile(nproc):
    """Namelist reads through oft_read_ifile: group lookup, missing groups, and changes to the input file during a run."""
    assert io_setup(5, nproc=nproc)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("parse_mode", (PARSE_SERIAL, PARSE_BCAST, PARSE_INIT))
@pytest.mark.parametrize("test_id", (1,2,3,4))
def test_base_mpi(test_id, parse_mode):
    """XML parsing on 2 MPI tasks: every task must see the full document when it is read on rank 0 and broadcast."""
    assert io_setup(test_id, parse_mode, nproc=2)


@pytest.mark.coverage
@pytest.mark.parametrize("nproc", (1, pytest.param(2, marks=pytest.mark.mpi)))
@pytest.mark.parametrize("contents,message", (
    (None, 'Input file does not exist.'),
    ('&test_io_options\n test_id=1\n/\n', 'No runtime options found in input file.'),
    ('&runtime_options\n bad_option=1\n/\n', 'Error parsing runtime options.'),
))
def test_bad_input_file(nproc, contents, message):
    """A missing input file, or one with missing or invalid runtime options, must abort all tasks cleanly in oft_init."""
    os.chdir(test_dir)
    if os.path.exists('oft_bad.in'):
        os.remove('oft_bad.in')
    if contents is not None:
        with open('oft_bad.in', 'w+') as fid:
            fid.write(contents)
    assert run_OFT("./test_xml oft_bad.in", nproc, 60, expect_abort=message)


@pytest.mark.coverage
@pytest.mark.parametrize("nproc", (1, pytest.param(2, marks=pytest.mark.mpi)))
def test_missing_file(nproc):
    """A missing XML input file must abort all tasks cleanly (no hang) with the oft_init error message."""
    assert io_setup(1, PARSE_INIT, nproc=nproc, xml_file='missing_file.xml',
                    expect_abort='XML file specified but does not exist.')


@pytest.mark.coverage
@pytest.mark.parametrize("nproc", (1, pytest.param(2, marks=pytest.mark.mpi)))
def test_malformed_file(nproc):
    """A malformed XML input file must abort all tasks cleanly (no hang) with the oft_init error message."""
    os.chdir(test_dir)
    with open('test_malformed.xml', 'w+') as fid:
        fid.write('<oft>\n  <test1>Unclosed element\n</oft>\n')
    assert io_setup(1, PARSE_INIT, nproc=nproc, xml_file='test_malformed.xml',
                    expect_abort='Error parsing XML input file')
