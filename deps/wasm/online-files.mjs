import {mountLocalFile} from './local-files.mjs';
const PAGE=256*1024, PAGES=32, SMALL_PAGE=32*1024;
function httpURL(url){const u=new URL(url);if(!['https:','http:'].includes(u.protocol))throw Error('Use an HTTP(S) URL');return u.href;}
async function request(url,start,end,signal,knownSize){
    const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);
    const abort=()=>controller.abort();signal?.addEventListener('abort',abort,{once:true});
    if(signal?.aborted)controller.abort();
    try{
        const response=await fetch(url,{headers:{Range:`bytes=${start}-${end}`},signal:controller.signal,credentials:'same-origin'});
        if(response.status!==206){await response.body?.cancel();throw Error(`HTTP ${response.status}: server must support byte ranges (206); whole-file downloads are disabled`);}
        const range=response.headers.get('Content-Range');
        const match=/^bytes (\d+)-(\d+)\/(\d+)$/.exec(range||'');
        let total,length;
        if(match){
            if(Number(match[1])!==start || Number(match[2])>end || Number(match[2])<start || !Number.isSafeInteger(Number(match[3]))){await response.body?.cancel();throw Error('Invalid Content-Range');}
            length=Number(match[2])-start+1;total=Number(match[3]);
            if(Number(match[2])!==Math.min(end,total-1)){await response.body?.cancel();throw Error('Incomplete HTTP byte range');}
        }else if(!range){
            // UCSC permits Range but does not expose Content-Range through CORS.
            // HEAD Content-Length is safelisted; require it and an exact partial length.
            total=knownSize;
            if(total===undefined){
                const head=await fetch(url,{method:'HEAD',signal:controller.signal,credentials:'same-origin'});
                total=head.ok?Number(head.headers.get('Content-Length')):0;
            }
            length=Math.min(end,total-1)-start+1;
            if(!Number.isSafeInteger(total)||total<=0||length<=0||Number(response.headers.get('Content-Length'))!==length){await response.body?.cancel();throw Error('Host must expose Content-Range, or provide HEAD and partial Content-Length headers');}
        }else{await response.body?.cancel();throw Error('Invalid Content-Range');}
        // Read at most the promised range, even if a broken host sends a whole file.
        const reader=response.body.getReader(),parts=[];let received=0;
        for(;;){const {done,value}=await reader.read();if(done)break;received+=value.length;if(received>length){await reader.cancel();throw Error('Server returned too much data for a byte range');}parts.push(value);}
        if(received!==length)throw Error('Truncated HTTP byte range');
        const data=new Uint8Array(length);let p=0;for(const part of parts){data.set(part,p);p+=part.length;}
        return {data,size:total,etag:response.headers.get('ETag')};
    }catch(error){if(controller.signal.aborted)throw Error(signal?.aborted?'Cancelled':'HTTP range request timed out');if(error instanceof TypeError)throw Error('Cannot fetch remote file: check its URL and browser CORS permissions');throw error;}
    finally{clearTimeout(timer);signal?.removeEventListener('abort',abort);}
}
// small: read little at first, and more at a time while the reads follow on from each other. For references, where
// a view needs a few KB
export async function remoteFile(url,{signal,status=()=>{},pageSize=PAGE,cachePages=PAGES,small=false}={}){
    if(small){pageSize=SMALL_PAGE;cachePages=PAGES*PAGE/SMALL_PAGE;}
    url=httpURL(url);const initial=await request(url,0,0,signal),cache=new Map();let expected=-1,run=1;
    const file={name:decodeURIComponent(new URL(url).pathname.split('/').pop()),size:initial.size,
        slice(start,end){return {async arrayBuffer(){
            start=Math.max(0,start);end=Math.min(file.size,end);
            const result=new Uint8Array(Math.max(0,end-start));
            for(let pos=start;pos<end;){
                const page=Math.floor(pos/pageSize),begin=page*pageSize;let bytes=cache.get(page);
                if(!bytes){
                    run=small&&page===expected?Math.min(run*2,PAGE/SMALL_PAGE):1;
                    let count=Math.max(run,small?Math.min(Math.ceil((end-begin)/pageSize),PAGE/SMALL_PAGE):1);
                    for(let n=1;n<count;++n)if(cache.has(page+n)){count=n;break;}
                    try{
                        const next=await request(url,begin,Math.min(begin+count*pageSize,file.size)-1,signal,file.size);
                        if(next.size!==file.size || (initial.etag&&next.etag&&initial.etag!==next.etag))throw Error('Remote file changed; close and reopen it');
                        for(let n=0;n*pageSize<next.data.length;++n)cache.set(page+n,count===1?next.data:next.data.slice(n*pageSize,(n+1)*pageSize));
                        bytes=cache.get(page);expected=page+count;
                        while(cache.size>Math.max(cachePages,count))cache.delete(cache.keys().next().value);
                    }catch(error){status(error.message);throw error;}
                }else{cache.delete(page);cache.set(page,bytes);}
                const n=Math.min(end-pos,bytes.length-(pos-begin));if(n<=0)throw Error('Invalid cached range');result.set(bytes.subarray(pos-begin,pos-begin+n),pos-start);pos+=n;
            }
            return result.buffer;
        }};}
    };return file;
}
export async function fetchCatalogue(url,{signal}={}){
    const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);
    const abort=()=>controller.abort();signal?.addEventListener('abort',abort,{once:true});if(signal?.aborted)controller.abort();
    try{
        const response=await fetch(httpURL(url),{signal:controller.signal,credentials:'same-origin'});if(!response.ok)throw Error(`Catalogue HTTP ${response.status}`);
        const reader=response.body.getReader(),parts=[];let size=0;
        for(;;){const {done,value}=await reader.read();if(done)break;size+=value.length;if(size>2*1024*1024){await reader.cancel();throw Error('Catalogue exceeds 2 MiB');}parts.push(value);}
        return await new Blob(parts).text();
    }catch(error){if(controller.signal.aborted)throw Error(signal?.aborted?'Cancelled':'Catalogue request timed out');throw error;}
    finally{clearTimeout(timer);signal?.removeEventListener('abort',abort);}
}
function indexCandidates(entry){if(entry.indexURL)return [entry.indexURL];const u=new URL(entry.url),path=u.pathname;
    const make=s=>{const v=new URL(u);v.pathname=s;return v.href;};
    if(entry.category==='reference')return [make(path+'.fai')];
    if(path.endsWith('.bam'))return [make(path+'.bai'),make(path.slice(0,-4)+'.bai'),make(path+'.csi')];
    if(path.endsWith('.cram'))return [make(path+'.crai'),make(path.slice(0,-5)+'.crai')];
    if(path.endsWith('.bcf'))return [make(path+'.csi')];
    if(/\.(gz|bgz)$/.test(path))return [make(path+'.tbi'),make(path+'.csi')];return [];
}
// Indexes are small compared with genomic data, but HTSlib scans them in full.
// Prepare once outside Asyncify so validation/reopening do not repeat serial HTTP reads.
const MAX_INDEX=64*1024*1024, INDEX_BLOCK=1024*1024;
async function readPreparedFile(file,options,label){
    const bytes=new Uint8Array(file.size);let next=0,completed=0;
    async function worker(){
        for(;;){const start=next;next+=INDEX_BLOCK;if(start>=file.size)return;
            const part=new Uint8Array(await file.slice(start,Math.min(start+INDEX_BLOCK,file.size)).arrayBuffer());
            bytes.set(part,start);completed+=part.length;
            options.status?.(`Loading ${label}: ${(completed/1048576).toFixed(1)} / ${(file.size/1048576).toFixed(1)} MiB…`);
        }
    }
    await Promise.all(Array.from({length:4},worker));return bytes;
}
// GW hands out the index of a BAM it shares one chromosome at a time. Starts with none, see src/web_index.h
async function partIndex(url,signal){
    if(!globalThis.GW_SHARED||!url.endsWith('.bai')||!url.startsWith(new URL('./f/',location.href).href))return null;
    const reply=await fetch(url+'?chrom=none',{signal,cache:'no-store',credentials:'same-origin'});
    if(!reply.ok||reply.headers.get('X-GW-Index')!=='part'){await reply.body?.cancel();return null;}
    return new Uint8Array(await reply.arrayBuffer());
}
async function prepareIndex(url,options){
    const controller=new AbortController(),abort=()=>controller.abort();
    options.signal?.addEventListener('abort',abort,{once:true});
    if(options.signal?.aborted)controller.abort();
    try{
        const file=await remoteFile(url,{...options,signal:controller.signal,pageSize:INDEX_BLOCK,cachePages:0});
        if(file.size>MAX_INDEX)throw Error('Index exceeds 64 MiB; use a smaller regional dataset or a server-backed viewer');
        return await readPreparedFile(file,options,'index');
    }catch(error){controller.abort();throw error;}
    finally{options.signal?.removeEventListener('abort',abort);}
}
let serial=0;
export async function prepareOnline(entry,{FS,Module,signal,status=()=>{}}){
    status('Checking HTTP range access…');const data=await remoteFile(entry.url,{signal,status,small:entry.category==='reference'});
    const name=data.name.replace(/[^a-zA-Z0-9_.-]/g,'_');if(!name)throw Error('URL needs a filename with a supported extension');
    const directory='/online/'+(++serial),mounted=[];const cleanup=()=>{for(const path of mounted)try{FS.unlink(path);}catch(ignore){}try{FS.rmdir(directory);}catch(ignore){}};
    try{
        let index,indexURL,inParts=false;const candidates=indexCandidates(entry);
        if(candidates.length){status('Checking index…');let last;for(const url of candidates){try{index=await partIndex(url,signal);inParts=!!index;index??=await prepareIndex(url,{signal,status});indexURL=url;break;}catch(error){if(signal?.aborted)throw error;last=error;}}
            if(!index)throw Error('Cannot read required index: '+last.message);
        }
        const textFile=/\.(bed|vcf|gff|gff3|gtf)$/.test(name);
        if(textFile&&data.size>16*1024*1024)throw Error('Unindexed text exceeds 16 MiB; use an indexed BGZF or bigBed/bigWig file');
        const result={...entry,url:directory+'/'+name,indexURL:'',compressedIndexURL:''};
        if(textFile){
            const bytes=await readPreparedFile(data,{status},'annotation');
            FS.mkdirTree(directory);FS.createDataFile(directory,name,bytes,true,false,false);
        }else result.url=mountLocalFile(FS,Module,directory,name,data);
        mounted.push(result.url);
        if(index){const suffix=entry.category==='reference'?'.fai':new URL(indexURL).pathname.endsWith('.csi')?'.csi':new URL(indexURL).pathname.endsWith('.crai')?'.crai':new URL(indexURL).pathname.endsWith('.bai')?'.bai':'.tbi';FS.createDataFile(directory,name+suffix,index,true,false,false);result.indexURL=directory+'/'+name+suffix;mounted.push(result.indexURL);}
        if(entry.category==='reference' && /\.(gz|bgz)$/.test(name)){
            const u=new URL(entry.url);u.pathname+='.gzi';const gzi=await prepareIndex(entry.compressedIndexURL||u.href,{signal,status});FS.createDataFile(directory,name+'.gzi',gzi,true,false,false);result.compressedIndexURL=directory+'/'+name+'.gzi';mounted.push(result.compressedIndexURL);
        }
        if(inParts)(Module.gwIndexParts??={})[result.url]=indexURL;
        (Module.gwOnlineSources??={})[result.url]=entry.url;  // for links to this view, see src/web_link.cpp
        return {entry:result,cleanup};
    }catch(error){cleanup();throw error;}
}

export async function fileSize(url){
    const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),10000);
    try{
        const response=await fetch(httpURL(url),{method:'HEAD',signal:controller.signal,credentials:'same-origin'});
        const length=response.headers.get('Content-Length');
        const size=length===null?-1:Number(length);
        return response.ok&&Number.isSafeInteger(size)&&size>=0?size:-1;
    }catch(ignore){return -1;}finally{clearTimeout(timer);}
}

/** Explicit full download, separate from the bounded regional streaming path. */
export async function downloadOnline(entry,{FS,directory,signal,progress=()=>{},maxBytes=512*1024*1024}){
    const url=httpURL(entry.url),name=new URL(url).pathname.split('/').pop().replace(/[^a-zA-Z0-9_.-]/g,'_');
    if(!name||name==='.'||name==='..')throw Error('The URL needs a filename');
    // As native GW names them; hg38 and hg19 share UCSC file names, so those get the assembly
    let filename=(entry.format==='ucsc-table'?entry.assembly+'.'+entry.providerId+'.bed':entry.format==='ucsc-raw'?entry.assembly+'.'+entry.providerId+'.tsv.gz':
        (entry.provider==='ucsc'&&entry.assembly?entry.assembly+'.':'')+name).replace(/[^a-zA-Z0-9_.-]/g,'_');
    FS.mkdirTree(directory);
    const exists=path=>{try{FS.lookupPath(path);return true;}catch(ignore){return false;}};
    const dot=filename.indexOf('.'),stem=dot<0?filename:filename.slice(0,dot),extension=dot<0?'':filename.slice(dot);
    let path=directory+'/'+filename;
    for(let n=2;exists(path)||exists(path+'.part')||exists(path+'.gz')||exists(path+'.gz.part');++n)path=directory+'/'+stem+'_'+n+extension;
    async function save(source,target){
        const temporary=target+'.part';let stream;
        try{
            if(signal?.aborted)throw Error('Download cancelled');
            progress(0,0);
            const response=await fetch(httpURL(source),{signal,credentials:'same-origin'});
            if(!response.ok)throw Error('Download HTTP '+response.status);
            if(!response.body)throw Error('This browser cannot stream downloads');
            const total=Number(response.headers.get('Content-Length'))||0;
            if(total>maxBytes){await response.body.cancel();throw Error('This file exceeds the browser download limit (512 MiB). Use Open for regional streaming, or download with native GW.');}
            stream=FS.open(temporary,'w');let received=0;
            const reader=response.body.getReader();
            try{
                for(;;){const {done,value}=await reader.read();if(done)break;
                    if(signal?.aborted)throw Error('Download cancelled');
                    if(received+value.length>maxBytes)throw Error('Browser download limit exceeded. Use Open for regional streaming, or download with native GW.');
                    const count=FS.write(stream,value,0,value.length,received);
                    if(count!==value.length)throw Error('Could not save complete download');
                    received+=count;progress(received,total);
                }
            }finally{await reader.cancel().catch(()=>{});}
            if(total&&received!==total)throw Error('Incomplete download');
            FS.close(stream);stream=null;FS.rename(temporary,target);
        }catch(error){if(stream)FS.close(stream);try{FS.unlink(temporary);}catch(ignore){}throw error;}
    }
    const result={...entry,url:path,indexURL:'',compressedIndexURL:''};
    const candidates=['ucsc-table','ucsc-raw'].includes(entry.format)?[]:indexCandidates(entry);
    if(candidates.length){let last;
        for(const candidate of candidates)try{
            const suffix=new URL(candidate).pathname.split('.').pop();
            const target=path+'.'+suffix;await save(candidate,target);result.indexURL=target;break;
        }catch(error){if(signal?.aborted)throw error;last=error;}
        if(!result.indexURL)throw Error('Data downloaded, but its required index failed: '+last?.message);
    }
    if(entry.category==='reference'&&/\.(gz|bgz)$/.test(new URL(url).pathname)){
        const u=new URL(url);u.pathname+='.gzi';result.compressedIndexURL=path+'.gzi';
        await save(entry.compressedIndexURL||u.href,result.compressedIndexURL);
    }
    if(entry.format==='ucsc-table'){
        // A table sorted by position (most UCSC tables) becomes a bgzipped BED with a tabix index,
        // so GW reads only the region in view rather than holding millions of rows in memory.
        // An unsorted one is downloaded again as plain BED.
        let converted;
        try{converted=await convertTable(url,path,entry.tableColumns,{FS,signal,progress,maxBytes,indexed:true});}
        catch(error){if(!(error instanceof UnsortedTable))throw error;
            converted=await convertTable(url,path,entry.tableColumns,{FS,signal,progress,maxBytes,indexed:false});}
        result.url=converted.path;result.indexURL=converted.index;result.format='bed';result.tableColumns='';
    }else await save(url,path);
    return result;
}

class UnsortedTable extends Error{}

// BGZF: gzip members of at most 64 KiB, with the 'BC' extra field giving the member's size
const BGZF_INPUT=0xff00;
const BGZF_EOF=new Uint8Array([31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,27,0,3,0,0,0,0,0,0,0,0,0]);
const CRC_TABLE=(()=>{const t=new Uint32Array(256);for(let n=0;n<256;n++){let c=n;for(let k=0;k<8;k++)c=c&1?0xEDB88320^(c>>>1):c>>>1;t[n]=c>>>0;}return t;})();
function crc32(bytes){let c=0xFFFFFFFF;for(let i=0;i<bytes.length;i++)c=CRC_TABLE[(c^bytes[i])&0xFF]^(c>>>8);return (c^0xFFFFFFFF)>>>0;}
async function bgzfBlock(bytes){
    const data=new Uint8Array(await new Response(new Blob([bytes]).stream().pipeThrough(new CompressionStream('deflate-raw'))).arrayBuffer());
    const block=new Uint8Array(26+data.length),view=new DataView(block.buffer);
    if(block.length>65536)throw Error('BGZF block too large');
    block.set([31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0]);view.setUint16(16,block.length-1,true);
    block.set(data,18);view.setUint32(18+data.length,crc32(bytes),true);view.setUint32(22+data.length,bytes.length,true);
    return block;
}
async function bgzf(bytes){
    const parts=[];for(let i=0;i<bytes.length;i+=BGZF_INPUT)parts.push(await bgzfBlock(bytes.subarray(i,i+BGZF_INPUT)));
    parts.push(BGZF_EOF);return new Uint8Array(await new Blob(parts).arrayBuffer());
}

// Tabix index of a sorted BED (htslib's binning scheme: 16 kb windows, 5 levels).
// Offsets are added as block number * 65536 + offset in block, then mapped to file offsets.
function reg2bin(beg,end){--end;
    if(beg>>14===end>>14)return 4681+(beg>>14);if(beg>>17===end>>17)return 585+(beg>>17);
    if(beg>>20===end>>20)return 73+(beg>>20);if(beg>>23===end>>23)return 9+(beg>>23);
    if(beg>>26===end>>26)return 1+(beg>>26);return 0;}
class TabixIndex{
    constructor(){this.refs=[];this.names=new Set();this.ref=null;}
    add(chrom,beg,end,vBeg,vEnd){
        if(!Number.isSafeInteger(beg)||!Number.isSafeInteger(end)||beg<0)throw Error('Invalid UCSC table coordinate');
        if(end<=beg)end=beg+1;
        if(end>2**29)throw new UnsortedTable('Position beyond the tabix limit');
        let ref=this.ref;
        if(!ref||ref.name!==chrom){
            if(this.names.has(chrom))throw new UnsortedTable('Chromosomes are not contiguous');
            this.names.add(chrom);ref=this.ref={name:chrom,bins:new Map(),linear:[],lastBeg:0};this.refs.push(ref);
        }
        if(beg<ref.lastBeg)throw new UnsortedTable('Rows are not sorted by position');
        ref.lastBeg=beg;
        const bin=reg2bin(beg,end);let chunks=ref.bins.get(bin);
        if(!chunks)ref.bins.set(bin,chunks=[]);
        if(chunks.length&&chunks[chunks.length-1]===vBeg)chunks[chunks.length-1]=vEnd;else chunks.push(vBeg,vEnd);
        for(let w=beg>>14,last=(end-1)>>14;w<=last;++w)if(ref.linear[w]===undefined)ref.linear[w]=vBeg;
    }
    bytes(map){
        let size=44,names='';
        for(const ref of this.refs){names+=ref.name+'\0';size+=8+ref.linear.length*8;for(const chunks of ref.bins.values())size+=8+chunks.length*8;}
        const nameBytes=new TextEncoder().encode(names);size+=nameBytes.length;
        const out=new Uint8Array(size),view=new DataView(out.buffer);let p=0;
        const i32=v=>{view.setInt32(p,v,true);p+=4;},u64=v=>{view.setUint32(p,v%4294967296,true);view.setUint32(p+4,Math.floor(v/4294967296),true);p+=8;};
        out.set([84,66,73,1]);p=4;
        i32(this.refs.length);i32(0x10000);i32(1);i32(2);i32(3);i32(35);i32(0);  // BED: 0-based, cols 1-3, '#' comments
        i32(nameBytes.length);out.set(nameBytes,p);p+=nameBytes.length;
        for(const ref of this.refs){
            i32(ref.bins.size);
            for(const [bin,chunks] of ref.bins){view.setUint32(p,bin,true);p+=4;i32(chunks.length/2);for(const v of chunks)u64(map(v));}
            i32(ref.linear.length);let last=0;
            for(const v of ref.linear){if(v!==undefined)last=map(v);u64(last);}
        }
        u64(0);  // no unplaced records
        if(p!==size)throw Error("Tabix index size mismatch");
        return out;
    }
}

// Download a UCSC table dump, converting rows to BED as they arrive
async function convertTable(url,path,columns,{FS,signal,progress,maxBytes,indexed}){
    if(typeof DecompressionStream==='undefined'||typeof TextDecoderStream==='undefined'||(indexed&&typeof CompressionStream==='undefined'))
        throw Error('This browser cannot convert UCSC table downloads');
    const target=indexed?path+'.gz':path,temporary=target+'.part',indexPath=target+'.tbi';
    let stream=null,reader=null;
    try{
        if(signal?.aborted)throw Error('Download cancelled');
        progress(0,0);
        const response=await fetch(url,{signal,credentials:'same-origin'});
        if(!response.ok)throw Error('Download HTTP '+response.status);
        if(!response.body)throw Error('This browser cannot stream downloads');
        const total=Number(response.headers.get('Content-Length'))||0;let received=0;
        const counted=response.body.pipeThrough(new TransformStream({transform(chunk,controller){received+=chunk.length;progress(received,total);controller.enqueue(chunk);}}));
        reader=counted.pipeThrough(new DecompressionStream('gzip')).pipeThrough(new TextDecoderStream()).getReader();
        stream=FS.open(temporary,'w');
        // Rows fill blocks of BGZF_INPUT bytes (1 MiB unindexed); full blocks are written after each chunk
        const capacity=indexed?BGZF_INPUT:1<<20,encoder=new TextEncoder(),index=indexed?new TabixIndex():null;
        let block=new Uint8Array(capacity),used=0,sealed=[],offsets=[],position=0,pending='';
        const add=row=>{
            const bed=tableRowToBed(row,columns);if(!bed)return;
            const bytes=encoder.encode(bed);
            if(bytes.length>capacity)throw Error('UCSC table row is too large');
            if(used+bytes.length>capacity){sealed.push(block.subarray(0,used));block=new Uint8Array(capacity);used=0;}
            if(index){
                const t1=bed.indexOf('\t'),t2=bed.indexOf('\t',t1+1),t3=bed.indexOf('\t',t2+1);
                const v=(offsets.length+sealed.length)*65536+used;
                index.add(bed.slice(0,t1),Number(bed.slice(t1+1,t2)),Number(bed.slice(t2+1,t3)),v,v+bytes.length);
            }
            block.set(bytes,used);used+=bytes.length;
        };
        const write=async()=>{
            const ready=sealed;sealed=[];
            const blocks=indexed?await Promise.all(ready.map(bgzfBlock)):ready;
            for(const bytes of blocks){
                if(position+bytes.length>maxBytes)throw Error('Converted table exceeds the browser download limit');
                if(FS.write(stream,bytes,0,bytes.length,position)!==bytes.length)throw Error('Could not save converted track');
                offsets.push(position);position+=bytes.length;
            }
        };
        for(;;){
            const {done,value}=await reader.read();if(done)break;
            if(signal?.aborted)throw Error('Download cancelled');
            const rows=(pending+value).split('\n');pending=rows.pop();
            if(pending.length>16*1024*1024)throw Error('UCSC table row is too large');
            for(const row of rows)add(row);
            if(sealed.length)await write();
        }
        if(total&&received!==total)throw Error('Incomplete download');
        if(pending)add(pending);
        if(used)sealed.push(block.subarray(0,used));
        await write();
        if(indexed){
            if(position+BGZF_EOF.length>maxBytes)throw Error('Converted table exceeds the browser download limit');
            FS.write(stream,BGZF_EOF,0,BGZF_EOF.length,position);
        }
        FS.close(stream);stream=null;
        if(indexed)FS.writeFile(indexPath,await bgzf(index.bytes(v=>offsets[Math.floor(v/65536)]*65536+v%65536)));
        FS.rename(temporary,target);
        return {path:target,index:indexed?indexPath:''};
    }catch(error){
        try{FS.unlink(temporary);}catch(ignore){}try{FS.unlink(indexPath);}catch(ignore){}
        throw error;
    }finally{if(stream)FS.close(stream);if(reader)await reader.cancel().catch(()=>{});}
}

export function tableRowToBed(row,columns){
    if(!row||row[0]==='#')return '';
    const values=row.replace(/\r$/,'').split('\t'),names=columns.split(',');
    if(values.length!==names.length)throw Error('UCSC table does not match its column schema');
    const fields=Object.fromEntries(names.map((name,i)=>[name,values[i]]));
    const number=value=>{if(!/^\d+$/.test(value))throw Error('Invalid UCSC table coordinate');const n=Number(value);if(!Number.isSafeInteger(n))throw Error('Invalid UCSC table coordinate');return n;};
    // genoName/genoStart/genoEnd/repName: RepeatMasker (rmsk) tables
    const chrom=fields.chrom??fields.genoName;
    const start=number(fields.chromStart??fields.txStart??fields.genoStart),end=number(fields.chromEnd??fields.txEnd??fields.genoEnd);
    if(!chrom||end<start)throw Error('Invalid UCSC interval');
    const strand=['+','-'].includes(fields.strand)?fields.strand:'.';
    const score=/^\d+$/.test(fields.score||'')?Math.min(1000,Number(fields.score)):0;
    const bed=[chrom,start,end,fields.name??fields.name2??fields.repName??'.',score,strand];
    const countText=fields.exonCount??fields.blockCount;
    if(countText!==undefined){
        const count=number(countText);if(count>1000000)throw Error('Too many UCSC exon blocks');
        const list=value=>(value||'').split(',').filter(value=>value!=='').map(number);
        const starts=list(fields.exonStarts??fields.chromStarts??fields.blockStarts),ends=list(fields.exonEnds),sizes=list(fields.blockSizes);
        if(starts.length!==count||(ends.length?ends.length:sizes.length)!==count)throw Error('Invalid UCSC exon blocks');
        const relative=starts.map(pos=>ends.length?pos-start:pos),lengths=starts.map((pos,i)=>ends.length?ends[i]-pos:sizes[i]);
        if(relative.some((pos,i)=>pos<0||lengths[i]<0||pos+lengths[i]>end-start))throw Error('Exon outside UCSC transcript');
        const thickStart=number(fields.thickStart??fields.cdsStart??String(start)),thickEnd=number(fields.thickEnd??fields.cdsEnd??String(end));
        if(thickStart<start||thickEnd<thickStart||thickEnd>end)throw Error('Invalid UCSC coding interval');
        bed.push(thickStart,thickEnd,0,count,lengths.join(',')+',',relative.join(',')+',');
    }
    return bed.join('\t')+'\n';
}
