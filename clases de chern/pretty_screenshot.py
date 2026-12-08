"""
pretty_screenshot.py — Launch the toric_app with pre-filled nice data
and auto-compute so you can take a screenshot of the real app.

Usage: python pretty_screenshot.py
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


from toric_app import ToricApp


def main():
    app = ToricApp()

    # Pre-fill with a nice example (tangent bundle on P²)
    # The defaults are already TP² so we just trigger compute
    app.root.after(500, app._on_compute)

    # Also pre-fill the calculator divisor and trigger it
    def run_calculator():
        app._set_text(app.divisor_var, "2, 0, 0")
        app._on_calculate()

    app.root.after(1000, run_calculator)

    # Make window bigger for screenshot
    app.root.geometry("1300x800")

    app.run()


if __name__ == "__main__":
    main()
