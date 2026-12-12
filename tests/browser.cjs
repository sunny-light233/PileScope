/* Optional smoke test. Requires Playwright and a Chromium installation. */
const { chromium } = require("playwright");
const { pathToFileURL } = require("node:url");
const { resolve } = require("node:path");
const assert = require("node:assert/strict");
const fs = require("node:fs");

(async () => {
  fs.mkdirSync("runs/check", {recursive:true});
  const browser = await chromium.launch({executablePath:process.env.CHROME_PATH,headless:true});
  try {
    const page = await browser.newPage({viewport:{width:1366,height:850}});
    const errors = [];
    page.on("pageerror", e=>errors.push(e.message));
    for (const name of ["test","stress","complex"]) {
      const folder = resolve("demo",name);
      const metrics = JSON.parse(fs.readFileSync(resolve(folder,"metrics.json")));
      await page.goto(pathToFileURL(resolve(folder,"report.html")).href);
      assert.equal(await page.locator(".item").count(),metrics.candidates);
      assert.ok(await page.locator(".seq").count()>2);
      await page.screenshot({path:"runs/check/"+name+".png"});
      await page.selectOption("#kind","INS");
      await page.locator(".item").first().click();
      assert.equal(await page.locator(".type").textContent(),"INS");
      await page.click('[data-channel="质量"]');
      assert.match(await page.locator("#legend").textContent(),/质量/);
      await page.click('[data-channel="链向"]');
      await page.click('[data-channel="同聚物"]');
      assert.match(await page.locator("#legend").textContent(),/一致性/);
      await page.selectOption("#kind","");
      await page.selectOption("#status","FP");
      assert.equal(await page.locator(".item").count(),metrics.model.fp);
      await page.fill("#search","unknown");
      assert.equal(await page.locator(".item").count(),0);
      await page.fill("#search","");
      await page.click("#assess");
      assert.ok(await page.locator(".matrix").isVisible());
      await page.screenshot({path:"runs/check/eval.png"});
      for(const via of ["stats","fusion"]){
        await page.click('[data-via="'+via+'"]');
        assert.equal(await page.locator(".item").count(),metrics.routing[via]);
        await page.click("#assess");
      }
      const received = page.waitForEvent("download");
      await page.click("#save");
      const download = await received;
      const content = fs.readFileSync(await download.path(),"utf8");
      assert.equal(content,fs.readFileSync(resolve(folder,"calls.vcf"),"utf8").replaceAll("\r\n","\n"));
      await page.setViewportSize({width:390,height:844});
      await page.click("#browse");
      assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      await page.screenshot({path:"runs/check/mobile.png",fullPage:true});
      await page.setViewportSize({width:1366,height:850});
      console.log(name,"OK");
    }
    const real = resolve("validation","NA12878");
    await page.goto(pathToFileURL(resolve(real,"report.html")).href);
    assert.match(await page.title(),/NA12878/);
    assert.equal(await page.locator(".item").count(),69);
    assert.match(await page.locator(".position").textContent(),/10004769/);
    assert.match(await page.locator(".context").textContent(),/复核 0\/1/);
    const selectedVisible=()=>page.evaluate(()=>{
      const list=document.querySelector("#list").getBoundingClientRect();
      const item=document.querySelector("#list [aria-current]").getBoundingClientRect();
      return item.top>=list.top && item.bottom<=list.bottom;
    });
    assert.ok(await selectedVisible());
    assert.equal(await page.locator(".winning b").textContent(),"67.36%");
    await page.screenshot({path:"runs/check/na.png"});
    await page.click("#expand");
    assert.ok(await page.locator(".pile.enlarged").isVisible());
    await page.locator(".gridbox").evaluate(box=>box.scrollTop=200);
    await page.click('[data-channel="质量"]');
    assert.equal(await page.locator(".gridbox").evaluate(box=>box.scrollTop),200);
    await page.keyboard.press("Escape");
    assert.equal(await page.locator(".enlarged").count(),0);
    await page.click('[data-channel="碱基"]');
    await page.selectOption("#status","Excluded");
    assert.equal(await page.locator(".item").count(),346);
    await page.click("#assess");
    assert.equal(await page.locator(".locus").count(),3);
    await page.screenshot({path:"runs/check/na_eval.png"});
    await page.click('[data-reason="long_indel"]');
    assert.equal(await page.locator(".item").count(),10);
    await page.click("#assess");
    await page.getByText("chr20:10001436",{exact:true}).first().click();
    assert.equal(await page.locator(".position .GT").count(),1);
    assert.ok(await selectedVisible());
    await page.setViewportSize({width:390,height:844});
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    await page.click("#assess");
    assert.ok(await page.locator(".errors").evaluate(t=>t.scrollWidth<=t.parentElement.clientWidth));
    assert.equal(await page.locator(".overview .facts b").count(),5);
    assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    console.log("NA12878 OK");
    assert.deepEqual(errors,[]);
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
