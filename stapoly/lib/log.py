""" Helper file to handle centralized logging
"""

import logging
import logging.config

DEFAULT_LOGGING = {
    "version": 1,
    "disable_existing_loggers": False,
    "formatters": {
        "formatter_1": {
            "()": "logging.Formatter",
            "format": "{levelname}({asctime}): \n{message}",
            "style": "{",
        }
    },
    "handlers": {
        "stream": {
            "level": "INFO",
            "class": "logging.StreamHandler",
            "formatter": "formatter_1",
        },
        "logfile": {
            "level": "INFO",
            "class": "logging.FileHandler",
            "formatter": "formatter_1",
            "filename": "log.stapoly",
        },
    },
    "loggers": {
        "stapoly": {
            "handlers": ["stream", "logfile"],
            "level": "INFO",
            "propagate": False,
        }
    },
}


def _splash_screen(emitter):
    # Splash screen
    record = logging.makeLogRecord(
        {
            "level": logging.INFO,
            "levelname": "INFO",
            "msg": "  ____  _____  ____  ____ \n"
            " / ___\\/__ __\\/  _ \\/  __\\\n"
            " \\___ |  | |  | |-|||  __/\n"
            " \\____/  \\_/  \\_/ \\|\\_/  \n"
            "\n"
            " Structure and Trajectory Analysis of Polymers"
            "\n version = 0.0.0",
        }
    )
    emitter(record)


def init_logging():
    """Logger init, to be called in mains"""
    logging.config.dictConfig(DEFAULT_LOGGING)
    main_logger = logging.getLogger("stapoly")

    # creating a record is not very smart but comes in handy
    # if you add handler to a logger in a second time and want to output
    # it only on a given handler
    for handler in main_logger.handlers:
        _splash_screen(handler.emit)
