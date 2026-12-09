"""Exceptions and warnings raised by wooldid."""

from __future__ import annotations

import warnings

__all__ = [
    "WooldidError",
    "WooldidNotImplementedError",
    "WooldidWarning",
    "MessageLog",
]


class WooldidError(Exception):
    """An error that stops estimation.

    ``rc`` carries the return code the Stata command exits with in the same
    situation (198 for invalid syntax, 459 for a failed estimability check, and
    so on), so code written against the Stata behaviour can branch on it.
    ``messages`` holds the cautions and notes the Stata command prints before it
    stops with this error (they are also issued as warnings), in order.
    """

    def __init__(self, message: str, rc: int = 198) -> None:
        super().__init__(message)
        self.message = message
        self.rc = int(rc)
        self.messages: list[str] = []

    def __str__(self) -> str:
        if not self.message and self.messages:
            # the Stata command stops with no text of its own after the listing it
            # printed (verbose); the exception shows that listing
            return "\n".join(self.messages) + f"\n[r({self.rc})]"
        return f"{self.message} [r({self.rc})]"


class WooldidNotImplementedError(WooldidError, NotImplementedError):
    """An option of the Stata command that this implementation does not provide."""

    def __init__(self, message: str) -> None:
        super().__init__(message, rc=198)


class WooldidWarning(UserWarning):
    """A caution or note: estimation continues, the message says what to check."""


class MessageLog:
    """Collects the cautions and notes of one run, in the order they were issued.

    Each message is also emitted through :mod:`warnings` (category
    :class:`WooldidWarning`) unless the log is quiet, which replications are.
    """

    def __init__(self, quiet: bool = False, transform=None) -> None:
        self.quiet = quiet
        self.transform = transform
        self.messages: list[str] = []

    def caution(self, text: str) -> None:
        """Record a message (``Caution: ...`` or ``Note: ...``) and warn."""
        if self.transform is not None:
            text = self.transform(text)
        self.messages.append(text)
        if not self.quiet:
            warnings.warn(text, WooldidWarning, stacklevel=3)

    def note(self, text: str) -> None:
        """Record an informational line without raising a warning."""
        if self.transform is not None:
            text = self.transform(text)
        self.messages.append(text)
