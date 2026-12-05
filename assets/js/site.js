(()=>{const b=document.querySelector('.toggle'),n=document.querySelector('.links');if(b&&n)b.addEventListener('click',()=>{const o=n.classList.toggle('open');b.setAttribute('aria-expanded',String(o));});document.querySelectorAll('.links a').forEach(a=>a.addEventListener('click',()=>{n?.classList.remove('open');b?.setAttribute('aria-expanded','false')}));const y=document.querySelector('#year');if(y)y.textContent=new Date().getFullYear();
const target=document.querySelector('[data-course-catalogue]');if(!target)return;
const base='/computational_physics-course/';
const el=(tag,cls,txt)=>{const node=document.createElement(tag);if(cls)node.className=cls;if(txt!==undefined)node.textContent=txt;return node;};
fetch(base+'course/catalog.json',{cache:'no-store'}).then(r=>{if(!r.ok)throw new Error('Catalogue unavailable');return r.json();}).then(data=>{
 const courses=Array.isArray(data.courses)?data.courses:[];
 target.replaceChildren();
 if(!courses.length){target.append(el('p','lead','No courses have been published yet.'));return;}
 courses.forEach((course,index)=>{
  const card=el('article','card');
  card.append(el('span','num',String(index+1).padStart(2,'0')+' / '+(course.category||'COURSE').toUpperCase()));
  card.append(el('h3','',course.title||course.slug));
  if(course.subtitle)card.append(el('p','course-subtitle',course.subtitle));
  card.append(el('p','',course.description||''));
  if(course.level)card.append(el('span','pill',course.level));
  if(Array.isArray(course.tags)&&course.tags.length){const tags=el('p','course-tags',course.tags.join(' · '));card.append(tags);}
  if(Array.isArray(course.modules)&&course.modules.length){const details=el('details','course-modules');details.append(el('summary','',course.modules.length+' learning modules'));const list=el('ul','');course.modules.forEach(m=>{const li=el('li','');li.append(el('strong','',m.title||'Module'));if(m.description)li.append(document.createTextNode(' — '+m.description));list.append(li);});details.append(list);card.append(details);}
  const actions=el('div','course-actions');
  if(course.course_page){const a=el('a','', 'Course material →');a.href=course.course_page;actions.append(a);}
  if(course.workspace_path){const a=el('a','', 'Open notebooks ↗');a.href=base+'lab/tree/'+course.workspace_path.split('/').map(encodeURIComponent).join('/');actions.append(a);}
  else if(course.workspace_url){const a=el('a','', 'Open JupyterLab ↗');a.href=course.workspace_url;actions.append(a);}
  card.append(actions);target.append(card);
 });
}).catch(()=>{target.replaceChildren(el('p','notice','The course catalogue could not be loaded. Please refresh the page in a moment.'));});
})();