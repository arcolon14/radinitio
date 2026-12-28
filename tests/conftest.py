def pytest_addoption(parser):
    parser.addoption('--update-baseline', action='store_true',
                     help='Save the current output as the new baseline (see test_baseline.py)')
