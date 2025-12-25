import logging
import sys


def setup_logger(verbosity: int):
    logger = logging.getLogger("subsampler")
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler(sys.stdout)
    fmt = logging.Formatter(
        fmt="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    handler.setFormatter(fmt)

    handler.setLevel(logging.DEBUG if verbosity >= 1 else logging.INFO)
    logger.handlers = []
    logger.addHandler(handler)
    logger.propagate = False
    return logger
