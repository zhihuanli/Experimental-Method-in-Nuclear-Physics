const fs=require('node:fs'), path=require('node:path');
const dir=process.argv[2];
let katex;
if(fs.existsSync(path.join(dir,'katex.min.js'))){
  katex=require(path.join(dir,'katex.min.js'));
}else{
  // The bundled VS Code renderer ships as a webview module.
  const vm=require('node:vm');
  const src=fs.readFileSync(path.join(dir,'katex.js'),'utf8');
  if(!src.includes('var un=import.meta'))throw Error('Use the KaTeX dist directory.');
  katex=vm.runInNewContext(src.slice(0,src.lastIndexOf("var un=import.meta"))+"\nrn();",Object.create(null));
}
const equations=JSON.parse(fs.readFileSync(0,'utf8'));
process.stdout.write(JSON.stringify(equations.map(([source,block])=>katex.renderToString(source,
  {displayMode:block,output:'htmlAndMathml',strict:'ignore',throwOnError:true,trust:false}))));
