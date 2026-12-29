# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Messages meant for display, with a stable code so that applications can translate them"""


class Message(str):
    """English text; ``code`` identifies the message, ``details`` holds the values used in it."""

    def __new__(cls, text, code="", **details):
        self = super().__new__(cls, text)
        self.code, self.details = code, details
        return self


class DisplayError(Exception):
    """Base of all errors whose text can be shown to users"""

    def __init__(self, text, code="", **details):
        super().__init__(text if isinstance(text, Message) else Message(text, code, **details))

    @property
    def message(self):
        return self.args[0]

    @property
    def code(self):
        return self.message.code

    @property
    def details(self):
        return self.message.details
