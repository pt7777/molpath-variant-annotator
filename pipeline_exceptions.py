# pipeline_exceptions.py
class PipelineAborted(Exception):
    """Wird geworfen, wenn die Pipeline durch den Benutzer abgebrochen wurde."""
    pass