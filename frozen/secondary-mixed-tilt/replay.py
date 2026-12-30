"""Run all validated parts, including the inclusion of the event on the graph."""

from event import locate, invariants
from gradient import check_domain
from continuation import verify

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    check_domain()
    event = locate()
    invariants(event)
    verify(event)
    print("PASS: isolated event, local reduction and connection to s2.")
