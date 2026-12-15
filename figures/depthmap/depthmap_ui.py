# depthmap_ui.py  version 1  (2026-12-13)  (was biggie_ui.py version 1)
"""Small window for depthmap.py (TCT-depthmap): fill in the settings, press Run, follow the progress, see a preview.
Run:  python depthmap_ui.py"""
import os, sys, re, subprocess, threading, queue, signal, time
import tkinter as tk
from tkinter import ttk, filedialog

HERE = os.path.dirname(os.path.abspath(__file__))

class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title('TCT-depthmap: TC-level pictures of big random triangulations')
        self.proc = None; self.q = queue.Queue(); self.t_start = None
        self.v = dict(n=tk.StringVar(value='100000'), regions=tk.IntVar(value=4), sizes=tk.StringVar(value='varied'),
                      waist=tk.StringVar(value='medium'), organic=tk.DoubleVar(value=0.5), rootlayer=tk.BooleanVar(value=False),
                      corners=tk.IntVar(value=4), separators=tk.StringVar(value='3'), shrink=tk.StringVar(value='40'),
                      quality=tk.StringVar(value='normal'), res=tk.StringVar(value='8k'), colours=tk.StringVar(value='both'),
                      tree=tk.BooleanVar(value=True), seed=tk.StringVar(value='1'), out=tk.StringVar(value=os.path.join(HERE, 'depthmap_out')))
        left = ttk.Frame(self, padding=10); left.grid(row=0, column=0, sticky='ns')
        right = ttk.Frame(self, padding=10); right.grid(row=0, column=1, sticky='nsew')
        self.columnconfigure(1, weight=1); self.rowconfigure(0, weight=1)
        row = 0
        def add(label, widget, tip=''):
            nonlocal row
            ttk.Label(left, text=label).grid(row=row, column=0, sticky='w', pady=2)
            widget.grid(row=row, column=1, sticky='we', pady=2)
            if tip: ttk.Label(left, text=tip, foreground='#777').grid(row=row, column=2, sticky='w', padx=6)
            row += 1
        def head(text):
            nonlocal row
            ttk.Label(left, text=text, font=('TkDefaultFont', 10, 'bold')).grid(row=row, column=0, columnspan=3, sticky='w', pady=(10, 2)); row += 1
        head('Graph')
        add('Vertices', ttk.Entry(left, textvariable=self.v['n'], width=10), '1,000 to 200,000')
        add('Deep regions', ttk.Spinbox(left, from_=1, to=8, textvariable=self.v['regions'], width=8), '1 = plain uniform graph')
        add('Region sizes', ttk.Combobox(left, values=['equal', 'varied'], textvariable=self.v['sizes'], width=8, state='readonly'))
        add('Waists', ttk.Combobox(left, values=['sparse', 'medium', 'full'], textvariable=self.v['waist'], width=8, state='readonly'), 'gaps between regions')
        add('Organic', ttk.Scale(left, from_=0, to=1.5, variable=self.v['organic']), '0 = smooth, 1.5 = wild')
        add('Seed', ttk.Entry(left, textvariable=self.v['seed'], width=10), 'another number = another graph')
        head('Root and outline')
        self.cb_root = ttk.Checkbutton(left, text='draw the root layer (outline: triangle)', variable=self.v['rootlayer'], command=self.update_state)
        add('', self.cb_root)
        self.sp_corners = ttk.Spinbox(left, from_=3, to=8, textvariable=self.v['corners'], width=8)
        add('Corners', self.sp_corners, 'without root layer = root degree')
        head('Layout')
        add('Separator size', ttk.Entry(left, textvariable=self.v['separators'], width=10), '1 = off, 3 = default')
        add('Shrink outer faces', ttk.Entry(left, textvariable=self.v['shrink'], width=10), '0 = off, 40 = default')
        add('Quality', ttk.Combobox(left, values=['fast', 'normal', 'fine'], textvariable=self.v['quality'], width=8, state='readonly'))
        head('Pictures')
        add('Resolution', ttk.Combobox(left, values=['4k', '8k', 'both'], textvariable=self.v['res'], width=8, state='readonly'))
        add('Colours', ttk.Combobox(left, values=['normal', 'flipped', 'both'], textvariable=self.v['colours'], width=8, state='readonly'), 'flipped: deep = light')
        add('', ttk.Checkbutton(left, text='TC tree picture', variable=self.v['tree']))
        fo = ttk.Frame(left); ttk.Entry(fo, textvariable=self.v['out'], width=24).pack(side='left', fill='x', expand=True)
        ttk.Button(fo, text='…', width=3, command=self.browse).pack(side='left')
        add('Output folder', fo)
        self.est = ttk.Label(left, text='', foreground='#555'); self.est.grid(row=row, column=0, columnspan=3, sticky='w', pady=(10, 2)); row += 1
        bf = ttk.Frame(left); bf.grid(row=row, column=0, columnspan=3, sticky='we', pady=6); row += 1
        self.b_run = ttk.Button(bf, text='Run', command=self.run); self.b_run.pack(side='left')
        self.b_stop = ttk.Button(bf, text='Stop', command=self.stop, state='disabled'); self.b_stop.pack(side='left', padx=4)
        ttk.Button(bf, text='Open folder', command=self.open_folder).pack(side='left')
        self.status = ttk.Label(left, text='ready'); self.status.grid(row=row, column=0, columnspan=3, sticky='w'); row += 1
        self.preview = ttk.Label(right, text='(preview appears here when a picture is done)', anchor='center')
        self.preview.pack(fill='both', expand=False)
        self.log = tk.Text(right, height=18, width=90, font=('Consolas' if os.name == 'nt' else 'Courier', 9))
        sb = ttk.Scrollbar(right, command=self.log.yview); self.log.configure(yscrollcommand=sb.set)
        self.log.pack(side='left', fill='both', expand=True, pady=(8, 0)); sb.pack(side='right', fill='y', pady=(8, 0))
        for var in self.v.values(): var.trace_add('write', lambda *a: self.update_state())
        self.update_state(); self.after(200, self.poll)

    def update_state(self):
        self.sp_corners.configure(state='disabled' if self.v['rootlayer'].get() else 'normal')
        try:
            n = int(self.v['n'].get())
            f = {'fast': 0.3, 'normal': 1.0, 'fine': 1.6}[self.v['quality'].get()]
            mins = 2 + 33 * f * (n / 100000) ** 1.1 + (1 if self.v['res'].get() != '4k' else 0)
            self.est.configure(text=f'estimated time: about {mins:.0f} minutes')
        except Exception:
            self.est.configure(text='')

    def browse(self):
        d = filedialog.askdirectory(initialdir=self.v['out'].get() or HERE)
        if d: self.v['out'].set(d)

    def open_folder(self):
        d = self.v['out'].get(); os.makedirs(d, exist_ok=True)
        if os.name == 'nt': os.startfile(d)
        elif sys.platform == 'darwin': subprocess.Popen(['open', d])
        else: subprocess.Popen(['xdg-open', d])

    def args(self):
        g = lambda k: self.v[k].get()
        a = ['--n', str(int(g('n'))), '--regions', str(int(g('regions'))), '--sizes', g('sizes'), '--waist', g('waist'),
             '--organic', f"{float(g('organic')):.2f}", '--separators', str(float(g('separators'))),
             '--shrink-outer', str(float(g('shrink'))), '--quality', g('quality'), '--res', g('res'),
             '--colours', g('colours'), '--seed', str(int(g('seed'))), '--out', g('out')]
        a += ['--root-layer'] if g('rootlayer') else ['--corners', str(int(g('corners')))]
        if not g('tree'): a.append('--no-tree')
        return a

    def run(self):
        try: a = self.args()
        except Exception as e:
            self.status.configure(text=f'check the settings: {e}'); return
        self.log.delete('1.0', 'end'); self.t_start = time.time()
        self.log.insert('end', 'python depthmap.py ' + ' '.join(a) + '\n\n')
        kw = dict(stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1, cwd=HERE,
                  env=dict(os.environ, PYTHONUNBUFFERED='1'))
        if os.name == 'nt': kw['creationflags'] = subprocess.CREATE_NEW_PROCESS_GROUP
        else: kw['start_new_session'] = True
        self.proc = subprocess.Popen([sys.executable, os.path.join(HERE, 'depthmap.py')] + a, **kw)
        threading.Thread(target=self.reader, args=(self.proc,), daemon=True).start()
        self.b_run.configure(state='disabled'); self.b_stop.configure(state='normal'); self.status.configure(text='running …')

    def reader(self, p):
        for line in p.stdout: self.q.put(line)
        p.wait(); self.q.put(('END', p.returncode))

    def stop(self):
        if not self.proc: return
        if os.name == 'nt': subprocess.call(['taskkill', '/F', '/T', '/PID', str(self.proc.pid)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        else: os.killpg(self.proc.pid, signal.SIGTERM)
        self.status.configure(text='stopped')

    def poll(self):
        try:
            while True:
                item = self.q.get_nowait()
                if isinstance(item, tuple):
                    ok = item[1] == 0
                    self.status.configure(text=f"{'done' if ok else 'ended with an error'} after {(time.time() - self.t_start) / 60:.1f} minutes")
                    self.b_run.configure(state='normal'); self.b_stop.configure(state='disabled'); self.proc = None
                else:
                    self.log.insert('end', item); self.log.see('end')
                    m = re.match(r'saved (.+\.png)', item)
                    if m and '_tree_' not in m.group(1): self.show(m.group(1))
        except queue.Empty:
            pass
        if self.t_start and self.proc: self.status.configure(text=f'running … {(time.time() - self.t_start) / 60:.1f} minutes')
        self.after(300, self.poll)

    def show(self, path):
        try:
            from PIL import Image, ImageTk
            Image.MAX_IMAGE_PIXELS = None
            im = Image.open(path); im.thumbnail((800, 450))
            self.img = ImageTk.PhotoImage(im); self.preview.configure(image=self.img, text='')
        except Exception as e:
            self.preview.configure(text=f'saved {os.path.basename(path)} (no preview: {e})')

if __name__ == '__main__':
    App().mainloop()
