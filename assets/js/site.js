(()=>{const b=document.querySelector('.toggle'),n=document.querySelector('.links');if(b&&n)b.addEventListener('click',()=>{const o=n.classList.toggle('open');b.setAttribute('aria-expanded',String(o));});document.querySelectorAll('.links a').forEach(a=>a.addEventListener('click',()=>{n?.classList.remove('open');b?.setAttribute('aria-expanded','false')}));const y=document.querySelector('#year');if(y)y.textContent=new Date().getFullYear();
const target=document.querySelector('[data-course-catalogue]');if(!target)return;
const base='/computational_physics-course/';
const el=(tag,cls,txt)=>{const node=document.createElement(tag);if(cls)node.className=cls;if(txt!==undefined)node.textContent=txt;return node;};
fetch(base+'course/catalog.json',{cache:'no-store'}).then(r=>{if(!r.ok)throw new Error('Course catalogue unavailable');return r.json();}).then(data=>{
 const courses=Array.isArray(data.courses)?data.courses:[];
 target.replaceChildren();
 if(!courses.length){target.append(el('p','lead','No courses have been published yet.'));return;}
 courses.forEach((course,index)=>{
  const card=el('article','card');
  card.append(el('span','num',String(index+1).padStart(2,'0')+' / COURSE'));
  card.append(el('h3','',course.title||course.slug));
  card.append(el('p','',course.description||''));
  const pdfs=Array.isArray(course.pdfs)?course.pdfs:[];
  if(pdfs.length){
   const label=el('p','course-subtitle',pdfs.length===1?'Course PDF':'Course PDFs');
   card.append(label);
   const list=el('ul','course-pdf-list');
   pdfs.forEach(pdf=>{const li=el('li','');const a=el('a','',pdf.name);a.href=pdf.url;a.target='_blank';a.rel='noopener';li.append(a);list.append(li);});
   card.append(list);
  }
  const actions=el('div','course-actions');
  if(course.course_page){const a=el('a','', 'Course page →');a.href=course.course_page;actions.append(a);}
  if(course.workspace_url){const a=el('a','', 'Open code workspace ↗');a.href=course.workspace_url;actions.append(a);}
  card.append(actions);target.append(card);
 });
}).catch(()=>{target.replaceChildren(el('p','notice','Course materials could not be loaded. Please refresh the page in a moment.'));});
})();