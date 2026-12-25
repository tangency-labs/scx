"""Optional test with Playwright and installed Chrome. Use the generated SCX.html."""
from pathlib import Path
from io import BytesIO
from PIL import Image
import sys
from playwright.sync_api import sync_playwright

with sync_playwright() as p:
    browser = p.chromium.launch(channel="chrome", headless=True, args=["--enable-gpu"])
    page = browser.new_page(viewport={"width": 1280, "height": 780})
    page.on("pageerror", lambda error: print(error))
    page.on("console", lambda msg: print(msg.text) if msg.type == "error" else None)
    page.goto(Path(sys.argv[1]).resolve().as_uri())
    page.wait_for_function("window.rendered || !document.querySelector('#problem').hidden")
    assert page.locator("#problem").is_hidden(), page.locator("#problem").inner_text()
    print(browser.version, page.locator("#status").text_content().encode("ascii", "ignore"))
    page.locator("#check").click()
    page.wait_for_function("!document.querySelector('#check').disabled")
    result = page.evaluate("window.probeResult")
    assert result and result["pages"] == 24, page.locator("#report").inner_text()
    print(result)
    for i, name in enumerate(("Delta wing", "Boolean study")):
        page.select_option("#fixture", label=name)
        page.locator("#name").get_by_text(name).wait_for()
        if i:
            page.locator("#cut").focus()
            page.keyboard.press("Home")
            for _ in range(5):
                page.keyboard.press("PageUp")
            page.check("#grid")
        page.evaluate("() => new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(true))))")
        assert page.locator("#problem").is_hidden()
        pixels = page.locator("canvas").screenshot(omit_background=True)
        rgba = Image.open(BytesIO(pixels)).convert("RGBA")
        # Require varied colours on opaque pixels within the canvas itself.
        counts = rgba.getcolors(rgba.width * rgba.height)
        colours = {p[:3] for _, p in counts if p[3] > 240}
        assert len(colours) > 32, f"{name}: blank or flat canvas"
        assert page.locator("#problem").is_hidden()
        page.screenshot(path=f"scene{i}.png")
    # Simulate a terminal device error while the check is awaiting a result.
    page.evaluate("""async () => {
        window.probeResult = null;
        window.probe = async () => {
            fail("simulated device loss");
            return {pages: 24, report: []};
        };
        await document.querySelector("#check").onclick();
    }""")
    assert page.locator("#check").is_disabled()
    assert page.locator("#problem").is_visible()
    assert page.evaluate("window.probeResult") is None
    browser.close()
