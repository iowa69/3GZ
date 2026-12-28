// sources.mjs - the list of engine files, in order. The HTML file and the command line both use it.
import { readFileSync } from 'node:fs';
const here = new URL('./src/', import.meta.url);
export const ENGINE = ['config', 'numeric', 'gzip', 'fasta', 'kmers', 'anchors', 'align', 'variants', 'proteins', 'reads', 'compare', 'tables'];
export const read = name => readFileSync(new URL(name, here), 'utf8');
export const engineCode = () => ENGINE.map(name => `// ===== src/${name}.js =====\n${read(name + '.js')}`).join('\n');
