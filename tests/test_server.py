"""
Tests of the CIFcurator server (server/cifcurator_server.py) used by several people: job numbers,
privacy of the jobs, deletion after the retention time, the email at the end of a job, reruns
of a job from a later step (reusing its downloads), the limits per job (--max-entries,
--max-csm, --job-timeout-hours), the dataset summary at the end of a curation and the structural
analysis jobs (pipeline.py _analysis).

The pipeline is replaced by a small fake script, and smtplib.SMTP by a fake that records the
messages, so these tests are offline and take a few seconds. TestHTTP starts the server on
127.0.0.1 (a free port) for the duration of the test.
"""

import io
import json
import os
import re
import shutil
import sys
import tempfile
import textwrap
import threading
import time
import unittest
import urllib.error
import urllib.request
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'server'))
import cifcurator_server as srv  # noqa: E402

ADDRESS = 'someone@example.org'

FAKE_PIPELINE = textwrap.dedent('''
    import json, os, sys, time, zipfile
    args = sys.argv[1:]
    if args[0] == '_analysis':
        # A structural analysis: chain X9 fails; the points it read are left in analysis/points
        projdir = args[args.index('--projdir') + 1]
        zip_path = args[args.index('--zip') + 1]
        os.makedirs(os.path.join(projdir, 'logs'), exist_ok=True)
        os.makedirs(os.path.join(projdir, 'analysis', 'points'), exist_ok=True)
        with open(os.path.join(projdir, 'logs', 'args.json'), 'w') as f:
            json.dump(args, f)
        with open(os.path.join(projdir, 'analysis', 'points', 'pdb_00001abc+01.aaaa.bbbb.v1.points.tsv'), 'w') as f:
            f.write('points\\n')
        failed = 'X9' in args[args.index('--chains') + 1].split(',')
        steps = [{'key': 'summary', 'title': 'summary', 'state': 'done' if '--redo-summary' in args else 'skipped'},
                 {'key': 'common', 'title': 'common', 'state': 'failed' if failed else 'done'},
                 {'key': 'zip', 'title': 'zip', 'state': 'done'}]
        with open(os.path.join(projdir, 'logs', 'steps.json'), 'w') as f:
            json.dump({'steps': steps}, f)
        with zipfile.ZipFile(zip_path, 'w') as z:
            z.writestr('analysis/report.pdf', 'report')
        if failed:
            with open(os.path.join(projdir, 'logs', 'error.txt'), 'w') as f:
                f.write('only 0 structures contain chain X9')
            sys.exit(1)
        sys.exit(0)
    keyword = args[0]
    if keyword == 'slow':
        time.sleep(60)
    projdir = args[args.index('--projdir') + 1]
    zip_path = args[args.index('--zip') + 1]
    start = args[args.index('--start-step') + 1] if '--start-step' in args else None
    os.makedirs(os.path.join(projdir, 'logs'), exist_ok=True)
    with open(os.path.join(projdir, 'logs', 'args.json'), 'w') as f:
        json.dump(args, f)
    if start is None and keyword != 'nodownload':
        for bank in ('raw_bank', 'clean_bank'):
            os.makedirs(os.path.join(projdir, bank))
            with open(os.path.join(projdir, bank, 'pdb_00001abc+01.cif'), 'w') as f:
                f.write('data_1ABC\\n')
        with open(os.path.join(projdir, 'logs', 'download.log'), 'w') as f:
            f.write('downloaded\\n')
    os.makedirs(os.path.join(projdir, 'standard_MolID_bank'), exist_ok=True)
    with open(os.path.join(projdir, 'input_file.txt'), 'w') as f:
        f.write('PROTEIN:A\\n')
    # The record of the steps: 'fail' fails in Step 3, 'fail4' in Step 4 (the earlier steps done or reused);
    # 'nosummary' ends with a dataset summary that could not be made (a warning, the job still succeeds)
    order = ['download', 'exclude', 'molid', 'chainid', 'residueid', 'summary', 'zip']
    failed = {'nodownload': 'download', 'fail': 'molid', 'fail4': 'chainid'}.get(keyword)
    first = order.index(start) if start else 0
    steps, state = [], None
    for i, key in enumerate(order):
        if state in ('failed', 'pending'):
            state = 'pending'
        elif key == failed:
            state = 'failed'
        elif i < first:
            state = 'reused'
        else:
            state = 'skipped' if key == 'exclude' else 'warning' if key == 'summary' and keyword == 'nosummary' else 'done'
        steps.append({'key': key, 'title': key, 'state': state, 'finished': 1000.0})
    with open(os.path.join(projdir, 'logs', 'steps.json'), 'w') as f:
        json.dump({'steps': steps}, f)
    if failed:
        with open(os.path.join(projdir, 'logs', 'error.txt'), 'w') as f:
            f.write('Step 3 failed: fake error')
        sys.exit(1)
    os.makedirs(os.path.join(projdir, 'standard_ResidueID_bank'), exist_ok=True)
    with open(os.path.join(projdir, 'standard_ResidueID_bank', 'pdb_00001abc+01.cif'), 'w') as f:
        f.write('data_1ABC\\n')
    with open(os.path.join(projdir, 'logs', 'bank_chains.json'), 'w') as f:
        json.dump({'structures': 2, 'chains': {'A': 2, 'Ab': 1}}, f)
    if keyword != 'nosummary':
        os.makedirs(os.path.join(projdir, 'summary'), exist_ok=True)
        name = ''.join(c if c.isalnum() else '_' for c in keyword).strip('_')
        with open(os.path.join(projdir, 'summary', name + '_domains.csv'), 'w') as f:
            f.write('FileName,PDBid,Organism,Domain,Source\\npdb_00001abc+01.cif,1abc,X,Eukaryote,PDB\\n')
    with zipfile.ZipFile(zip_path, 'w') as z:
        z.writestr('result.txt', keyword)
''')


class FakeSMTP:
    """Records the messages instead of sending them."""
    sent = []
    fail = False

    def __init__(self, host, port, timeout=None, context=None):
        self.host, self.port = host, port

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def starttls(self, context=None):
        pass

    def login(self, user, password):
        self.user = user

    def send_message(self, msg):
        if FakeSMTP.fail:
            raise OSError('connection refused (fake)')
        FakeSMTP.sent.append(msg)


class ServerTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc-server-test-')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        script = os.path.join(self.tmp, 'fake_pipeline.py')
        with open(script, 'w') as f:
            f.write(FAKE_PIPELINE)
        patcher = mock.patch.object(srv, 'PIPELINE_SCRIPT', script)
        patcher.start()
        self.addCleanup(patcher.stop)
        smtp = mock.patch.object(srv.smtplib, 'SMTP', FakeSMTP)
        smtp.start()
        self.addCleanup(smtp.stop)
        FakeSMTP.sent = []
        FakeSMTP.fail = False
        self.log = io.StringIO()
        stderr = mock.patch.object(srv.sys, 'stderr', self.log)
        stderr.start()
        self.addCleanup(stderr.stop)
        self.mailer = srv.Mailer('smtp.example.org', 587, 'starttls', 'user', 'secret', 'CIFcurator <noreply@example.org>',
                                 max_per_day=3, counts_file=os.path.join(self.tmp, 'email_counts.json'))
        self.store = srv.JobStore(os.path.join(self.tmp, 'data'), 7, self.mailer, 'https://cifcurator.example.org')

    def submit(self, keyword='subtilisin carlsberg', email=None):
        return self.store.create(keyword, 80, email=email)

    def run_job(self, job):
        self.store.queue.get_nowait()
        self.store.run(job['id'])
        return self.store.get(job['id'])


class TestJobNumbers(unittest.TestCase):
    def test_format(self):
        ids = {srv.new_job_id() for _ in range(2000)}
        self.assertEqual(len(ids), 2000)
        for job_id in ids:
            self.assertRegex(job_id, r'^[2-9A-HJKMNP-Z]{16}$')
            self.assertNotRegex(job_id, '[01OIL]')
        self.assertEqual(srv.format_job_id('K7QF2M9XHT4PWN8D'), 'K7QF-2M9X-HT4P-WN8D')

    def test_typed_forms(self):
        for typed in ('K7QF-2M9X-HT4P-WN8D', 'k7qf2m9xht4pwn8d', ' k7qf 2m9x-ht4p wn8d '):
            self.assertEqual(srv.normalize_job_id(typed), 'K7QF2M9XHT4PWN8D')

    def test_rejected(self):
        for typed in ('', 'K7QF-2M9X-HT4P', 'K7QF2M9XHT4PWN8DX', 'K7QF2M9XHT4PWN80', 'K7QF2M9XHT4PWNOD',
                      '../../etc/passwd', 'K7QF2M9XHT4P/N8D', uuid_like(), None):
            with self.assertRaises(KeyError):
                srv.normalize_job_id(typed)


def uuid_like():
    return 'a' * 32


class TestJobs(ServerTestCase):
    def test_create(self):
        job = self.submit()
        self.assertRegex(job['id'], r'^[2-9A-HJKMNP-Z]{16}$')
        self.assertEqual(job['number'], srv.format_job_id(job['id']))
        self.assertNotIn(job['id'][:4], job['zip_name'])
        self.assertTrue(job['zip_name'].startswith('CIFcurator_subtilisin_carlsberg_'))
        status = self.store.status(job['number'].lower())
        self.assertEqual(status['id'], job['id'])
        self.assertEqual(status['queue_position'], 1)

    def test_unknown_job(self):
        with self.assertRaises(KeyError):
            self.store.status('K7QF-2M9X-HT4P-WN8D')
        with self.assertRaises(KeyError):
            self.store.status('../jobs')

    def test_run_done_and_failed(self):
        job = self.run_job(self.submit())
        self.assertEqual(job['state'], 'done')
        self.assertTrue(self.store.status(job['id'])['zip_ready'])
        self.assertAlmostEqual(job['expires'] - job['finished'], 7 * 86400, delta=1)
        job = self.run_job(self.submit('fail'))
        self.assertEqual(job['state'], 'failed')
        self.assertIn('fake error', job['error'])

    def test_cancel_with_typed_number(self):
        job = self.submit()
        self.store.cancel(job['number'].lower().replace('-', ' '))
        self.assertEqual(self.store.get(job['id'])['state'], 'cancelled')
        self.assertIsNone(self.store.status(job['id'])['queue_position'])

    def test_cancel_before_run(self):
        # Copilot review (PR #242): cancelled after the worker took the job from the queue, before run()
        job = self.submit()
        self.store.queue.get_nowait()
        self.store.cancel(job['id'])
        self.store.run(job['id'])
        self.assertEqual(self.store.get(job['id'])['state'], 'cancelled')
        self.assertFalse(os.path.exists(self.store.path(job['id'], 'pipeline.log')))

    def test_cancel_while_the_process_starts(self):
        # Copilot review (PR #242): cancelled after the process started, before run() registered it: the
        # process is stopped, the job stays cancelled
        job = self.submit('slow')
        self.store.queue.get_nowait()
        popen = srv.subprocess.Popen

        def start_then_cancel(*args, **kwargs):
            proc = popen(*args, **kwargs)
            self.store.cancel(job['id'])
            return proc
        started = time.time()
        with mock.patch.object(srv.subprocess, 'Popen', side_effect=start_then_cancel):
            self.store.run(job['id'])
        self.assertLess(time.time() - started, 30)
        self.assertEqual(self.store.get(job['id'])['state'], 'cancelled')

    def test_cancel_while_the_job_ends(self):
        # Copilot review (PR #242): the job ends by itself while it is being cancelled. Once the cancellation
        # is accepted, the job ends as cancelled, whichever of cancel() and run() calls finish() first.
        job = self.submit(email=ADDRESS)
        self.store.cancelled.add(job['id'])  # what cancel() does under the lock, before it calls finish()
        self.store.finish(job['id'], 'done')  # run(): the process had already ended
        self.assertEqual(self.store.get(job['id'])['state'], 'queued')
        self.store.finish(job['id'], 'cancelled', 'Cancelled by the user.')
        self.assertEqual(self.store.get(job['id'])['state'], 'cancelled')
        # the other order: the job was done before the user clicked Cancel
        job = self.run_job(self.submit(email=ADDRESS))
        finished = job['finished']
        self.assertEqual(self.store.cancel(job['id'])['state'], 'done')
        self.store.finish(job['id'], 'failed', 'late')
        job = self.store.get(job['id'])
        self.assertEqual((job['state'], job['finished']), ('done', finished))
        self.assertEqual(len(FakeSMTP.sent), 1)  # only the done job sent an email, once

    def test_unfinished_jobs_fail_on_restart(self):
        job = self.submit(email=ADDRESS)
        store = srv.JobStore(os.path.join(self.tmp, 'data'), 7, self.mailer, 'https://cifcurator.example.org')
        job = store.get(job['id'])
        self.assertEqual(job['state'], 'failed')
        self.assertIn('server was stopped', job['error'])
        self.assertEqual(len(FakeSMTP.sent), 1)


class TestRetention(ServerTestCase):
    def test_delete_expired(self):
        old = self.run_job(self.submit('old'))
        new = self.run_job(self.submit('new'))
        queued = self.submit('queued')
        self.assertEqual(self.store.delete_expired(now=old['expires'] - 1), [])
        self.store.update(new['id'], expires=old['expires'] + 3600)
        self.assertEqual(self.store.delete_expired(now=old['expires'] + 1), [old['id']])
        self.assertFalse(os.path.exists(self.store.path(old['id'])))
        with self.assertRaises(KeyError):
            self.store.status(old['id'])
        self.assertEqual(self.store.get(new['id'])['state'], 'done')
        # queued and running jobs are never deleted
        self.assertEqual(self.store.delete_expired(now=time.time() + 100 * 86400), [new['id']])
        self.assertEqual(self.store.get(queued['id'])['state'], 'queued')

    def test_never_delete(self):
        store = srv.JobStore(os.path.join(self.tmp, 'data0'), 0, self.mailer)
        job = store.create('x', 80)
        store.queue.get_nowait()
        store.run(job['id'])
        self.assertIsNone(store.get(job['id'])['expires'])
        self.assertEqual(store.delete_expired(now=time.time() + 1000 * 86400), [])

    def test_leftover_address_deleted(self):
        job = self.submit(email=ADDRESS)
        shutil.rmtree(self.store.path(job['id']))
        self.store.delete_expired()
        self.assertEqual(os.listdir(self.store.notify_dir), [])


class TestEmail(ServerTestCase):
    def job_files_text(self, job_id):
        text = ''
        for root, _, files in os.walk(self.store.path(job_id)):
            for name in files:
                with open(os.path.join(root, name), 'rb') as f:
                    text += f.read().decode('utf-8', 'replace')
        return text

    def test_done(self):
        job = self.submit(email=ADDRESS)
        self.assertTrue(job['notify'])
        self.assertNotIn(ADDRESS, json.dumps(self.store.status(job['id'])))
        self.assertNotIn(ADDRESS, self.job_files_text(job['id']))
        self.assertTrue(os.path.isfile(self.store.notify_path(job['id'])))
        job = self.run_job(job)
        self.assertEqual(len(FakeSMTP.sent), 1)
        msg = FakeSMTP.sent[0]
        body = msg.get_content()
        self.assertEqual(msg['To'], ADDRESS)
        self.assertIn('finished', msg['Subject'])
        self.assertIn(job['number'], msg['Subject'])
        self.assertIn('subtilisin carlsberg', msg['Subject'])
        self.assertIn('Job number: ' + job['number'], body)
        self.assertIn('https://cifcurator.example.org/?job=' + job['number'], body)
        self.assertIn('kept for 7 days', body)
        self.assertIn(srv.fmt_utc(job['expires']), body)
        self.assertFalse(os.path.exists(self.store.notify_path(job['id'])))

    def test_failed(self):
        self.run_job(self.submit('fail', email=ADDRESS))
        self.assertEqual(len(FakeSMTP.sent), 1)
        self.assertIn('failed', FakeSMTP.sent[0]['Subject'])
        self.assertNotIn('fake error', FakeSMTP.sent[0].get_content())

    def test_cancelled_no_email(self):
        job = self.submit(email=ADDRESS)
        self.store.cancel(job['id'])
        self.assertEqual(FakeSMTP.sent, [])
        self.assertFalse(os.path.exists(self.store.notify_path(job['id'])))

    def test_no_address(self):
        job = self.run_job(self.submit())
        self.assertFalse(job['notify'])
        self.assertEqual(FakeSMTP.sent, [])

    def test_daily_cap(self):
        for _ in range(5):
            self.run_job(self.submit(email=ADDRESS))
        self.assertEqual(len(FakeSMTP.sent), 3)
        self.assertIn('3 emails to this address today', self.log.getvalue())
        self.run_job(self.submit(email='other@example.org'))
        self.assertEqual(len(FakeSMTP.sent), 4)
        with open(self.mailer.counts_file) as f:
            self.assertNotIn(ADDRESS, f.read())

    def test_send_failure(self):
        FakeSMTP.fail = True
        job = self.run_job(self.submit(email=ADDRESS))
        self.assertEqual(job['state'], 'done')
        self.assertIn('Email not sent', self.log.getvalue())
        self.assertFalse(os.path.exists(self.store.notify_path(job['id'])))

    def test_no_smtp_host(self):
        self.store.mailer = srv.Mailer()
        self.run_job(self.submit(email=ADDRESS))
        self.assertEqual(FakeSMTP.sent, [])
        self.assertIn('only written here', self.log.getvalue())
        self.assertIn('Subject: CIFcurator job', self.log.getvalue())

    def test_keyword_in_subject_is_safe(self):
        subject, body = srv.job_email({'id': 'K7QF2M9XHT4PWN8D', 'keyword': 'x\r\nBcc: a@b.c' + 'y' * 100,
                                       'state': 'done', 'expires': None}, 'http://h', 7)
        self.assertNotIn('\n', subject)
        self.assertTrue(subject.endswith('...'))
        self.assertLessEqual(len(subject.partition(': ')[2]), 60)

    def test_clean_email(self):
        self.assertIsNone(srv.clean_email('  '))
        self.assertEqual(srv.clean_email(' a.b+c@cs.example.edu '), 'a.b+c@cs.example.edu')
        for bad in ('a', 'a@b', 'a b@c.org', 'a@b.org\nBcc: x@y.org', 'a@b.org, c@d.org', '<a@b.org>', 'x' * 250 + '@b.org'):
            with self.assertRaises(srv.InputError):
                srv.clean_email(bad)


class TestHTTP(ServerTestCase):
    def start(self, show_recent_jobs=False):
        handler = type('H', (srv.Handler,), {'store': self.store, 'show_recent_jobs': show_recent_jobs,
                                            'log_message': lambda *a: None})
        self.httpd = srv.ThreadingHTTPServer(('127.0.0.1', 0), handler)
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.addCleanup(self.httpd.server_close)
        self.addCleanup(self.httpd.shutdown)
        self.url = 'http://127.0.0.1:{0}'.format(self.httpd.server_port)

    def get(self, path):
        try:
            with urllib.request.urlopen(self.url + path) as res:
                return res.status, res.headers, res.read()
        except urllib.error.HTTPError as err:
            return err.code, err.headers, err.read()

    def post_form(self, fields, path='/api/jobs'):
        boundary = 'testboundary'
        body = ''.join('--{0}\r\nContent-Disposition: form-data; name="{1}"\r\n\r\n{2}\r\n'.format(boundary, k, v)
                       for k, v in fields.items()) + '--{0}--\r\n'.format(boundary)
        req = urllib.request.Request(self.url + path, data=body.encode(), method='POST',
                                     headers={'Content-Type': 'multipart/form-data; boundary=' + boundary})
        try:
            with urllib.request.urlopen(req) as res:
                return res.status, json.loads(res.read())
        except urllib.error.HTTPError as err:
            return err.code, json.loads(err.read())

    def test_no_job_list(self):
        self.start()
        self.submit()
        status, headers, body = self.get('/api/jobs')
        self.assertEqual(status, 404)
        self.assertNotIn(b'subtilisin', body)
        status, _, body = self.get('/api/config')
        self.assertEqual(json.loads(body), {'show_recent_jobs': False, 'retention_days': 7, 'max_entries': None,
                                            'max_csm': None, 'job_timeout_hours': None})

    def test_job_list_when_asked(self):
        self.start(show_recent_jobs=True)
        self.submit()
        status, _, body = self.get('/api/jobs')
        self.assertEqual(status, 200)
        self.assertEqual(len(json.loads(body)['jobs']), 1)
        self.assertTrue(json.loads(self.get('/api/config')[2])['show_recent_jobs'])

    def test_submit_and_check(self):
        self.start()
        status, job = self.post_form({'keyword': 'subtilisin carlsberg', 'threshold': '80', 'email': ADDRESS})
        self.assertEqual(status, 201)
        self.assertTrue(job['notify'])
        self.assertNotIn(ADDRESS, json.dumps(job))
        for typed in (job['number'], job['number'].lower(), job['id']):
            status, headers, body = self.get('/api/jobs/' + typed)
            self.assertEqual(status, 200)
            self.assertEqual(json.loads(body)['id'], job['id'])
            self.assertNotIn(ADDRESS.encode(), body)
            self.assertEqual(headers['Referrer-Policy'], 'no-referrer')
            self.assertEqual(headers['Cache-Control'], 'no-store')
        self.assertEqual(self.get('/api/jobs/K7QF-2M9X-HT4P-WN8D')[0], 404)
        self.assertEqual(self.get('/api/jobs/K7QF-2M9X-HT4P-WN8D/download')[0], 404)
        self.assertEqual(self.get('/api/jobs/..%2F..%2Fetc/download')[0], 404)

    def test_bad_email(self):
        self.start()
        status, data = self.post_form({'keyword': 'x', 'email': 'not an address'})
        self.assertEqual(status, 400)
        self.assertIn('email address', data['error'])

    def test_page(self):
        self.start()
        status, headers, body = self.get('/?job=K7QF-2M9X-HT4P-WN8D')
        self.assertEqual(status, 200)
        page = body.decode()
        for text in ('id="check-form"', 'name="email"', 'id="copy"', "It's the only way to find it again",
                     'id="recent-card" hidden', '/api/config'):
            self.assertIn(text, page)
        self.assertIn("frame-ancestors 'none'", headers['Content-Security-Policy'])


class TestRerun(ServerTestCase):
    INPUT = 'PROTEIN:A,Ab\n'
    REFERENCE = srv.clean_reference_json(b'{"A": "MAPSRKFF"}')

    def parent(self, **kw):
        job = self.store.create(kw.pop('keyword', 'subtilisin carlsberg'), kw.pop('threshold', 80), **kw)
        return self.run_job(job)

    def plan(self, parent, **kw):
        args = dict(keyword='subtilisin carlsberg', threshold=80)
        args.update(kw)
        return self.store.rerun_plan(parent['number'], **args)

    def rerun(self, parent, **kw):
        plan = self.plan(parent, **kw)
        self.assertNotIn('error', plan)
        keep = {k: kw.get(k) for k in ('keyword', 'threshold', 'csm', 'max_models', 'exclude')}
        job = self.store.create(keep['keyword'] or 'subtilisin carlsberg', keep['threshold'] or 80, plan['input_file'],
                                plan['reference_json'], bool(keep['csm']), keep['max_models'], keep['exclude'], rerun=plan)
        return job, plan

    def test_auto_step(self):
        parent = self.parent(exclude=['1xyz'])
        self.assertEqual(self.plan(parent, threshold=70, exclude=['1xyz'])['start_step'], 'residueid')
        self.assertEqual(self.plan(parent, reference_json=self.REFERENCE, exclude=['1XYZ'])['start_step'], 'chainid')
        self.assertEqual(self.plan(parent, input_file=self.INPUT, exclude=['1xyz'])['start_step'], 'molid')
        self.assertEqual(self.plan(parent, exclude=[])['start_step'], 'exclude')
        plan = self.plan(parent, threshold=50, input_file=self.INPUT, exclude=['1xyz'])
        self.assertEqual((plan['start_step'], plan['changed']), ('molid', ['molid', 'residueid']))
        self.assertEqual(plan['allowed_steps'], ['exclude', 'molid'])
        self.assertIn('rerun from Step 3; downloads are reused', plan['message'])

    def test_manual_step(self):
        parent = self.parent()
        plan = self.plan(parent, threshold=70, start_step='exclude')
        self.assertEqual(plan['start_step'], 'exclude')
        plan = self.plan(parent, reference_json=self.REFERENCE, start_step='residueid')
        self.assertIn('must start from Step 4 or earlier', plan['error'])
        self.assertEqual(plan['allowed_steps'], ['exclude', 'molid', 'chainid'])
        # Nothing changed: any step, but one must be chosen
        self.assertIn('Nothing is different', self.plan(parent)['error'])
        self.assertEqual(self.plan(parent, start_step='residueid')['start_step'], 'residueid')

    def test_kept_files(self):
        parent = self.parent(input_file=self.INPUT, reference_json=self.REFERENCE)
        plan = self.plan(parent, threshold=60, keep_input_file=True, keep_reference_json=True)
        self.assertEqual((plan['start_step'], plan['input_file'], plan['reference_json']), ('residueid', self.INPUT, self.REFERENCE))
        self.assertTrue(plan['parent_has_input_file'])
        # Not kept: back to automatic chain names, a change for Step 3
        self.assertEqual(self.plan(parent, threshold=60, keep_reference_json=True)['start_step'], 'molid')

    def test_not_a_rerun(self):
        parent = self.parent()
        self.assertIn('no job with the number', self.store.rerun_plan('K7QF-2M9X-HT4P-WN8D', 'subtilisin carlsberg', 80)['error'])
        self.assertIn('keyword and the computed', self.plan(parent, keyword='other', threshold=70)['error'])
        self.assertIn('keyword and the computed', self.plan(parent, csm=True, threshold=70)['error'])
        queued = self.store.create('subtilisin carlsberg', 80)
        self.assertIn('not ended yet', self.plan(queued, threshold=70)['error'])
        failed = self.parent(keyword='nodownload')
        self.assertEqual(failed['state'], 'failed')
        self.assertIn('did not finish downloading', self.plan(failed, keyword='nodownload', threshold=70)['error'])
        self.store.update(parent['id'], expires=time.time() - 1)
        self.assertIn('expired', self.plan(parent, threshold=70)['error'])

    def test_failed_parent_can_be_rerun(self):
        parent = self.parent(keyword='fail')
        self.assertEqual(parent['state'], 'failed')
        self.assertTrue(self.store.status(parent['id'])['can_rerun'])
        self.assertEqual(self.plan(parent, keyword='fail', input_file=self.INPUT)['start_step'], 'molid')

    def test_rerun_after_a_failed_step(self):
        # Copilot review (PR #242): a rerun must not start after the step that failed (its output is partial)
        parent = self.parent(keyword='fail4')
        self.assertEqual(parent['state'], 'failed')
        plan = self.plan(parent, keyword='fail4', threshold=70)
        self.assertEqual((plan['start_step'], plan['allowed_steps']), ('chainid', ['exclude', 'molid', 'chainid']))
        self.assertIn('did not finish Step 4', plan['message'])
        self.assertIn('did not finish Step 4', self.plan(parent, keyword='fail4', start_step='residueid')['error'])
        # Nothing changed: the rerun starts from the failed step by itself
        self.assertEqual(self.plan(parent, keyword='fail4')['start_step'], 'chainid')
        # A change before the failed step still starts there
        self.assertEqual(self.plan(parent, keyword='fail4', input_file=self.INPUT)['start_step'], 'molid')
        # A job that finished every step: any step
        self.assertEqual(self.plan(self.parent(), start_step='residueid')['start_step'], 'residueid')

    def test_rerun_shares_downloads(self):
        parent = self.parent()
        job, plan = self.rerun(parent, threshold=70)
        self.assertNotEqual(job['id'], parent['id'])
        old = self.store.path(parent['id'], 'project', 'clean_bank', 'pdb_00001abc+01.cif')
        new = self.store.path(job['id'], 'project', 'clean_bank', 'pdb_00001abc+01.cif')
        self.assertEqual(os.stat(old).st_ino, os.stat(new).st_ino)
        self.assertTrue(os.path.isfile(self.store.path(job['id'], 'project', 'standard_MolID_bank', '..', 'input_file.txt')))
        self.assertFalse(os.path.exists(self.store.path(job['id'], 'project', 'standard_ResidueID_bank')))
        job = self.run_job(job)
        self.assertEqual(job['state'], 'done')
        with open(self.store.path(job['id'], 'project', 'logs', 'args.json')) as f:
            args = json.load(f)
        self.assertEqual(args[args.index('--start-step') + 1], 'residueid')
        self.assertEqual(args[args.index('--threshold') + 1], '70')
        # The earlier job is unchanged, and its deletion does not touch the rerun
        self.assertEqual(self.store.get(parent['id'])['state'], 'done')
        shutil.rmtree(self.store.path(parent['id']))
        self.assertTrue(os.path.isfile(new))

    def test_parent_number_never_shown(self):
        parent = self.parent()
        job, _ = self.rerun(parent, threshold=70)
        self.assertEqual(self.store.get(job['id'])['parent'], parent['id'])
        status = json.dumps(self.store.status(job['id']))
        self.assertNotIn(parent['id'], status)
        self.assertNotIn(parent['number'], status)
        self.assertEqual(self.store.status(job['id'])['rerun']['start_step'], 'residueid')

    def test_expiry_inherited(self):
        parent = self.parent()
        self.store.update(parent['id'], expires=time.time() + 3 * 86400)
        job, plan = self.rerun(parent, threshold=70)
        self.assertNotIn('warning', plan)
        self.assertEqual(job['expires'], self.store.get(parent['id'])['expires'])
        job = self.run_job(job)
        self.assertAlmostEqual(job['expires'], time.time() + 3 * 86400, delta=5)
        # A rerun of the rerun is deleted with the first job too
        job2, _ = self.rerun(job, threshold=60)
        self.assertEqual(self.run_job(job2)['expires'], job['expires'])

    def test_warning_when_close(self):
        parent = self.parent()
        expires = time.time() + 5 * 3600
        self.store.update(parent['id'], expires=expires)
        plan = self.plan(parent, threshold=70)
        self.assertIn("This job's results will be deleted on " + srv.fmt_utc(expires), plan['warning'])
        self.assertIn('Download them before then', plan['warning'])

    def test_no_retention(self):
        store = srv.JobStore(os.path.join(self.tmp, 'data0'), 0, self.mailer)
        parent = store.create('x', 80)
        store.queue.get_nowait()
        store.run(parent['id'])
        plan = store.rerun_plan(parent['id'], 'x', 70)
        self.assertIsNone(plan['expires'])
        self.assertNotIn('deleted', plan['message'])

    def test_not_run_when_parent_expired_in_queue(self):
        parent = self.parent()
        self.store.update(parent['id'], expires=time.time() + 3600)
        job, _ = self.rerun(parent, threshold=70)
        self.store.update(job['id'], expires_at_most=time.time() - 1)  # the parent expired while the rerun waited
        job = self.run_job(job)
        self.assertEqual(job['state'], 'failed')
        self.assertIn('whose downloads this rerun reuses has expired', job['error'])
        self.assertNotIn('started', job)
        self.assertFalse(os.path.exists(self.store.path(job['id'], 'pipeline.log')))  # the pipeline never started
        self.assertIn(job['id'], self.store.delete_expired())

    def test_rerun_email(self):
        parent = self.parent()
        plan = self.plan(parent, threshold=70)
        job = self.store.create('subtilisin carlsberg', 70, email=ADDRESS, rerun=plan)
        self.run_job(job)
        body = FakeSMTP.sent[-1].get_content()
        self.assertIn('when the earlier job whose downloads this rerun reuses is deleted', body)
        self.assertNotIn(parent['number'], body)


class TestRerunHTTP(ServerTestCase):
    start, get, post_form = TestHTTP.start, TestHTTP.get, TestHTTP.post_form

    def test_rerun(self):
        self.start()
        parent = self.run_job(self.submit())
        form = {'keyword': 'subtilisin carlsberg', 'threshold': '65', 'parent': parent['number'].lower()}
        status, plan = self.post_form(form, '/api/rerun-plan')
        self.assertEqual((status, plan['start_step']), (200, 'residueid'))
        self.assertNotIn(parent['id'], json.dumps(plan))
        self.assertEqual(self.store.list()[0]['id'], parent['id'])  # nothing created
        status, plan = self.post_form(dict(form, start_step='nonsense'), '/api/rerun-plan')
        self.assertEqual(status, 400)
        status, job = self.post_form(dict(form, keyword='other'))
        self.assertEqual(status, 400)
        self.assertIn('keyword', job['error'])
        status, job = self.post_form(form)
        self.assertEqual(status, 201)
        self.assertEqual(job['rerun']['start_step'], 'residueid')
        self.assertNotIn(parent['id'], json.dumps(job))
        status, plan = self.post_form({'keyword': 'x'}, '/api/rerun-plan')
        self.assertEqual((status, plan['message']), (200, None))

    def test_editable_files(self):
        self.start()
        job = self.run_job(self.submit('fail'))
        status = self.store.status(job['id'])
        self.assertIn('input_file.txt', status['files'])
        code, headers, body = self.get('/api/jobs/{0}/file/input_file.txt'.format(job['number']))
        self.assertEqual((code, body), (200, b'PROTEIN:A\n'))
        self.assertIn('attachment', headers['Content-Disposition'])
        self.assertEqual(self.get('/api/jobs/{0}/file/job.json'.format(job['number']))[0], 404)
        self.assertEqual(self.get('/api/jobs/{0}/file/StandardSequences.json'.format(job['number']))[0], 404)
        # An uploaded file, when the step wrote none
        job = self.store.create('fail', 80, reference_json='{"A": "MK"}\n')
        job = self.run_job(job)
        code, _, body = self.get('/api/jobs/{0}/file/StandardSequences.json'.format(job['number']))
        self.assertEqual((code, body), (200, b'{"A": "MK"}\n'))

    def test_updated_input_file_replaces_input_file(self):
        # Step 3 writes updated_input_file.txt only when it renamed polymer chains: then it is the file to edit
        self.start()
        job = self.run_job(self.submit('fail'))
        self.assertNotIn('updated_input_file.txt', self.store.status(job['id'])['files'])
        with open(self.store.path(job['id'], 'project', 'updated_input_file.txt'), 'w') as f:
            f.write('PROTEIN:A,Ab\n')
        files = self.store.status(job['id'])['files']
        self.assertIn('updated_input_file.txt', files)
        self.assertNotIn('input_file.txt', files)
        code, _, body = self.get('/api/jobs/{0}/file/updated_input_file.txt'.format(job['number']))
        self.assertEqual((code, body), (200, b'PROTEIN:A,Ab\n'))

    def test_page(self):
        self.start()
        page = self.get('/')[2].decode()
        for text in ('name="parent"', 'name="start_step"', 'id="rerun"', '/api/rerun-plan', 'id="rerun-warning"',
                     'data-for="input_file"', 'data-for="reference_json"', 'data-for="exclude_file"',
                     '[hidden] { display:none !important; }'):
            self.assertIn(text, page)


class TestPipelineRerun(unittest.TestCase):
    """pipeline.py --start-step / --reuse-from, with the steps replaced by fakes."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc-rerun-test-')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.old = os.path.join(self.tmp, 'old')
        for out in ('raw_bank/a.cif', 'clean_bank/a.cif', 'clean_bank/b.cif', 'excluded_structures.txt',
                    'logs/excluded_files.txt', 'input_file.txt', 'clustering_storage/x/c.txt', 'standard_MolID_bank/a.cif',
                    'standard_ChainID_bank/a.cif', 'standard_ChainID_bank/StandardSequences.json',
                    'standard_ResidueID_bank/a.cif', 'residue_alignments/A.fasta', 'logs/download.log', 'logs/molid.log'):
            path = os.path.join(self.old, out)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, 'w') as f:
                f.write('b.cif\n' if out.endswith('excluded_files.txt') else out)

    def run_from(self, step, exclude=()):
        new = tempfile.mkdtemp(prefix='new-' + step, dir=self.tmp)
        srv.pipeline.reuse_outputs(self.old, new, step)
        p = srv.pipeline.Pipeline('kw', new, os.path.join(self.tmp, 'seq.fasta'), start_step=step, exclude=exclude)
        ran = []
        for key in ('download', 'exclude_structures', 'molid', 'chainid', 'residueid'):
            setattr(p, key, lambda key=key: ran.append(key))
        p.summary = lambda: None  # the dataset summary (TestSummaryStep)
        p.run_all()
        return new, p, ran

    def test_from_step5(self):
        new, p, ran = self.run_from('residueid')
        self.assertEqual(ran, ['residueid'])
        self.assertEqual([p.status[k]['state'] for k in ('download', 'exclude', 'molid', 'chainid')], ['reused'] * 4)
        self.assertEqual(p.excluded_files, ['b.cif'])
        self.assertEqual(os.stat(os.path.join(new, 'standard_ChainID_bank', 'a.cif')).st_ino,
                         os.stat(os.path.join(self.old, 'standard_ChainID_bank', 'a.cif')).st_ino)
        self.assertTrue(os.path.isfile(os.path.join(new, 'clustering_storage', 'x', 'c.txt')))
        for out in ('standard_ResidueID_bank', 'residue_alignments'):
            self.assertFalse(os.path.exists(os.path.join(new, out)))
        with open(os.path.join(new, 'logs', 'parameters.json')) as f:
            self.assertEqual(json.load(f)['start_step'], 'residueid')

    def test_from_step3(self):
        new, p, ran = self.run_from('molid')
        self.assertEqual(ran, ['molid', 'chainid', 'residueid'])
        for out in ('input_file.txt', 'clustering_storage', 'standard_MolID_bank', 'logs/molid.log'):
            self.assertFalse(os.path.exists(os.path.join(new, out)), out)
        self.assertTrue(os.path.isfile(os.path.join(new, 'excluded_structures.txt')))

    def test_from_exclusion(self):
        new, p, ran = self.run_from('exclude', exclude=['1abc'])
        self.assertEqual(ran, ['exclude_structures', 'molid', 'chainid', 'residueid'])
        self.assertFalse(os.path.exists(os.path.join(new, 'excluded_structures.txt')))
        new, p, ran = self.run_from('exclude')  # the list was emptied
        self.assertEqual(p.status['exclude']['state'], 'skipped')
        self.assertEqual(ran, ['molid', 'chainid', 'residueid'])

    def test_first_unfinished_step(self):
        first = srv.pipeline.first_unfinished_step
        self.assertIsNone(first({'download': 'done', 'exclude': 'skipped', 'molid': 'done', 'chainid': 'reused',
                                 'residueid': 'done'}))
        self.assertEqual(first({'download': 'done', 'exclude': 'skipped', 'molid': 'done', 'chainid': 'failed'}), 'chainid')
        self.assertEqual(first({'download': 'done', 'exclude': 'done', 'molid': 'running'}), 'molid')

    def test_no_start_after_a_failed_step(self):
        # Copilot review (PR #242): --reuse-from a run whose Step 4 failed cannot start from Step 5
        steps = [{'key': k, 'state': s} for k, s in (('download', 'done'), ('exclude', 'skipped'), ('molid', 'done'),
                                                     ('chainid', 'failed'), ('residueid', 'pending'))]
        with open(os.path.join(self.old, 'logs', 'steps.json'), 'w') as f:
            json.dump({'steps': steps}, f)
        new = os.path.join(self.tmp, 'new')
        with mock.patch('sys.stderr', io.StringIO()) as err, self.assertRaises(SystemExit):
            srv.pipeline.main(['kw', '--projdir', new, '--start-step', 'residueid', '--reuse-from', self.old])
        self.assertIn('did not finish the step chainid', err.getvalue())
        self.assertFalse(os.path.exists(new))  # nothing linked

    def test_missing_downloads(self):
        shutil.rmtree(os.path.join(self.old, 'clean_bank'))
        with self.assertRaises(srv.pipeline.StepFailed):
            self.run_from('molid')


class TestModelSequencesInStep3(unittest.TestCase):
    """Copilot review (PR #242): a rerun from Step 3 of a job with computed models, after a newer sequence file
    (weekly PDB release) replaced the one to which Step 1 added the model sequences."""

    def test_added_again(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import _support  # noqa: F401  (CIFcurator from this checkout's src/)
        from test_units import CSM_FILE
        from CIFcurator import cifcluster
        tmp = tempfile.mkdtemp(prefix='cifc-csm-step3-')
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        for bank in ('raw_bank', 'clean_bank'):
            os.makedirs(os.path.join(tmp, bank))
            with open(os.path.join(tmp, bank, 'AF-P99999-F1+01.cif'), 'w') as f:
                f.write(CSM_FILE)
        seqfile = os.path.join(tmp, 'pdb_seqres.fasta')
        with open(seqfile, 'w') as f:  # the new copy: PDB entries only
            f.write('>101m_A mol:protein length:3  MYOGLOBIN\nMVL\n')

        class Stop(Exception):
            pass
        seen = []

        def clustering(filelist, projdir, seqres_file):
            with open(seqres_file) as f:
                seen.append(f.read())
            raise Stop
        with mock.patch.object(cifcluster, 'run_clustering_pipeline', side_effect=clustering), \
                mock.patch('sys.stdout', io.StringIO()):
            for _ in range(2):  # twice: the sequences are not added again when they are there
                with self.assertRaises(Stop):
                    srv.pipeline.run_molid(os.path.join(tmp, 'clean_bank'), os.path.join(tmp, 'out'), tmp, seqfile)
        self.assertEqual(seen[0], seen[1])
        self.assertTrue(seen[0].startswith('>101m_A'))
        self.assertEqual(re.findall(r'^>(\S+)', seen[0], re.M), ['101m_A', 'AF-P99999-F1_A', 'AF-P99999-F1_B'])
        # Copilot review (PR #242): without a sequence file, none is made with only the models
        os.remove(seqfile)
        with mock.patch.object(cifcluster, 'run_clustering_pipeline', side_effect=Stop), \
                mock.patch('sys.stdout', io.StringIO()):
            with self.assertRaises(Stop):
                srv.pipeline.run_molid(os.path.join(tmp, 'clean_bank'), os.path.join(tmp, 'out'), tmp, seqfile)
        self.assertFalse(os.path.exists(seqfile))


class TestThirdReview(unittest.TestCase):
    """Copilot's 3rd review of PR #242 (issues in code that had not changed)."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc-review3-')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def test_long_name_list(self):
        # an exclusion list of 20 MB: read quickly (it is refused afterwards, MAX_EXCLUDED), in order, once each
        names = ['pdb_{0:08d}'.format(i) for i in range(300000)]
        started = time.time()
        got = srv.pipeline.read_name_list('\n'.join(names + names[:10]) + '\n# comment pdb_99999999\n')
        self.assertLess(time.time() - started, 10)
        self.assertEqual(got, names)

    def test_exclusion_step_saves_the_files_for_step_3(self):
        # A job that stops after the exclusion step, before Step 3, and is rerun from Step 3: the structures
        # are still left out
        projdir = os.path.join(self.tmp, 'proj')
        os.makedirs(os.path.join(projdir, 'clean_bank'))
        for name in ('pdb_00001abc+01.cif', 'pdb_00002abc+01.cif'):
            open(os.path.join(projdir, 'clean_bank', name), 'w').close()
        seqfile = os.path.join(self.tmp, 'seq.fasta')
        p = srv.pipeline.Pipeline('kw', projdir, seqfile, exclude=['1abc'])
        os.makedirs(p.logdir)
        with mock.patch('sys.stdout', io.StringIO()):
            p.exclude_structures()
        with open(os.path.join(p.logdir, 'excluded_files.txt')) as f:
            self.assertEqual(f.read(), 'pdb_00001abc+01.cif\n')
        rerun = os.path.join(self.tmp, 'rerun')
        srv.pipeline.reuse_outputs(projdir, rerun, 'molid')
        p2 = srv.pipeline.Pipeline('kw', rerun, seqfile, exclude=['1abc'], start_step='molid')
        p2.reuse('download')
        p2.reuse('exclude')
        self.assertEqual(p2.excluded_files, ['pdb_00001abc+01.cif'])

    def test_uploaded_input_file_goes_into_the_project(self):
        # so that it is in the zip, as input_file.txt (as the generated one)
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import _support  # noqa: F401  (CIFcurator from this checkout's src/)
        from test_units import CSM_FILE
        from CIFcurator import cifcluster
        from CIFcurator import cifcuratormolidcifutils as molidutils
        projdir = os.path.join(self.tmp, 'project')
        os.makedirs(os.path.join(projdir, 'clean_bank'))
        with open(os.path.join(projdir, 'clean_bank', 'AF-P99999-F1+01.cif'), 'w') as f:
            f.write(CSM_FILE)
        upload = os.path.join(self.tmp, 'inputs', 'my_chains.txt')
        os.makedirs(os.path.dirname(upload))
        with open(upload, 'w') as f:
            f.write('uploaded\n')

        class Stop(Exception):
            pass
        with mock.patch.object(cifcluster, 'run_clustering_pipeline'), \
                mock.patch.object(cifcluster, 'finding_problematic_cluster_results', return_value=({}, [])), \
                mock.patch.object(molidutils, 'read_input_file', side_effect=Stop), \
                mock.patch('sys.stdout', io.StringIO()):
            with self.assertRaises(Stop):
                srv.pipeline.run_molid(os.path.join(projdir, 'clean_bank'), os.path.join(projdir, 'out'), projdir,
                                       os.path.join(self.tmp, 'seq.fasta'), input_file=upload)
        with open(os.path.join(projdir, 'input_file.txt')) as f:
            self.assertEqual(f.read(), 'uploaded\n')

    def test_server_data_is_not_committed(self):
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '.gitignore')) as f:
            self.assertIn('server/server_data/', f.read().split())


class TestRelativePaths(unittest.TestCase):
    """The steps get paths relative to their working directory: the job number (in the path of projdir)
    must not end up in the files of the zip (logs, alignment headers, records)."""

    NUMBER = 'K7QF2M9XHT4PWN8D'

    def test_no_job_number_in_commands(self):
        tmp = tempfile.mkdtemp(prefix='cifc-relpath-test-')
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        job = os.path.join(tmp, 'jobs', self.NUMBER)
        projdir = os.path.join(job, 'project')
        for path in ('project/clean_bank/a.cif', 'project/standard_ResidueID_bank/a.cif', 'inputs/input_file.txt',
                     'inputs/StandardSequences.json'):
            os.makedirs(os.path.dirname(os.path.join(job, path)), exist_ok=True)
            open(os.path.join(job, path), 'w').close()
        seqfile = os.path.join(tmp, 'pdb_seqres.fasta')
        open(seqfile, 'w').close()
        p = srv.pipeline.Pipeline('kw', projdir, seqfile, input_file=os.path.join(job, 'inputs', 'input_file.txt'),
                                  reference_json=os.path.join(job, 'inputs', 'StandardSequences.json'), exclude=['1abc'])
        os.makedirs(p.logdir)
        p.excluded_files = ['pdb_00001abc+01.cif']  # and the file of the exclusion step:
        with open(os.path.join(p.logdir, 'excluded_files.txt'), 'w') as f:
            f.write('pdb_00001abc+01.cif\n')
        calls = []
        p.run = lambda key, cmd, cwd, answers=None, append=False: calls.append((cmd, cwd, answers or ''))
        for step in (p.download, p.molid, p.chainid, p.residueid):
            step()
        self.assertEqual(len(calls), 4)
        for cmd, cwd, answers in calls:
            args = cmd[2:]  # not python and the script of this checkout (not in the job's folder)
            self.assertNotIn(self.NUMBER, ' '.join(args) + answers)
            self.assertFalse([a for a in args if os.path.isabs(a)], cmd)
        # Each relative path leads to the right place from the working directory of its step
        download, molid, chainid, residueid = calls
        here = lambda call, arg: os.path.realpath(os.path.join(call[1], arg))
        self.assertEqual(here(download, '.'), os.path.realpath(projdir))
        self.assertEqual(here(download, download[0][download[0].index('--seqfile') + 1]), os.path.realpath(seqfile))
        self.assertEqual(here(molid, molid[0][molid[0].index('--input-file') + 1]),
                         os.path.realpath(os.path.join(job, 'inputs', 'input_file.txt')))
        self.assertTrue(os.path.isfile(here(molid, molid[0][molid[0].index('--exclude-file') + 1])))
        self.assertEqual(here(residueid, residueid[0][-1]), os.path.realpath(os.path.join(projdir, 'standard_ResidueID_bank')))
        self.assertIn('../inputs/StandardSequences.json', calls[2][2])
        self.assertIn('../standard_ChainID_bank', calls[3][0])

        # The command line in the log, and parameters.json
        p2 = srv.pipeline.Pipeline('kw', projdir, seqfile)
        p2.run('chainid', [sys.executable, '-c', 'pass'], cwd=projdir)
        with open(os.path.join(p2.logdir, 'chainid.log')) as f:
            self.assertEqual(f.readline(), '$ python -c pass\n')
        p.run = p2.run
        for key in ('download', 'exclude_structures', 'molid', 'chainid', 'residueid', 'summary'):
            setattr(p, key, lambda: None)
        p.run_all()
        with open(os.path.join(p.logdir, 'parameters.json')) as f:
            text = f.read()
        self.assertNotIn(self.NUMBER, text)
        self.assertEqual(json.loads(text)['input_file'], '../inputs/input_file.txt')


class TestLimits(ServerTestCase):
    """Limits per job for a server used by many people: PDB entries, computed models, run time."""

    SEQRES = ('>pdb_00001abc_A mol:protein length:8  TRIOSEPHOSPHATE ISOMERASE\nMKVLAAGG\n'
              '>pdb_00002abc_A mol:protein length:8  UNNAMED PROTEIN\nMKVLAAGG\n'  # same sequence: downloaded too
              '>pdb_00003abc_B mol:protein length:8  TRIOSEPHOSPHATE ISOMERASE\nWWWWWWWW\n'
              '>pdb_00004abc_A mol:protein length:8  LYSOZYME\nKVFGRCEL\n')

    def count(self, keyword, max_entries, seqres=SEQRES):
        seqfile = os.path.join(self.tmp, 'pdb_seqres.fasta')
        with open(seqfile, 'w') as f:
            f.write(seqres)
        import subprocess
        return subprocess.run([sys.executable, srv.pipeline.__file__, '_count', keyword, seqfile, '--max-entries',
                               str(max_entries)], env=srv.pipeline.package_env(), capture_output=True, text=True)

    def test_count_entries(self):
        res = self.count('triosephosphate isomerase', 3)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn('matches 3 PDB entries', res.stdout)
        res = self.count('triosephosphate isomerase', 2)
        self.assertEqual(res.returncode, 1)
        self.assertIn('matches 3 PDB entries, more than the 2 this server can curate', res.stderr)
        self.assertEqual(self.count('nothing like this', 1).returncode, 0)

    def test_count_leaves_out_model_names(self):
        # DEC2026, Copilot review (PR #242): a model added to the shared sequence file by an earlier job, named
        # like the keyword, does not make PDB entries with its sequence count (as in CIFcurator_Download.py)
        res = self.count('lysozyme', 5, self.SEQRES + '>AF-P99999-F1_A mol:protein length:8  LYSOZYME C\nWWWWWWWW\n')
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn('matches 1 PDB entries', res.stdout)  # 4abc only, not 3abc (sequence of the model)

    def test_pipeline_checks_before_download(self):
        seqfile = os.path.join(self.tmp, 'seq.fasta')
        with open(seqfile, 'w') as f:
            f.write(self.SEQRES)
        p = srv.pipeline.Pipeline('kw', os.path.join(self.tmp, 'proj'), seqfile, max_entries=50, update_seqfile=True)
        calls = []
        p.run = lambda key, cmd, cwd, answers=None, append=False: calls.append((cmd, append))
        with self.assertRaises(srv.pipeline.StepFailed):  # nothing downloaded by the fake run
            p.download()
        (count, append1), (download, append2) = calls
        self.assertEqual(count[2:4], ['_count', 'kw'])
        self.assertEqual(count[-3:], ['--max-entries', '50', '--update'])
        self.assertNotIn('--update', download)  # the sequence file was already downloaded by _count
        self.assertEqual((append1, append2), (False, True))
        calls.clear()
        p.max_entries = None
        with self.assertRaises(srv.pipeline.StepFailed):
            p.download()
        self.assertEqual(len(calls), 1)
        self.assertIn('--update', calls[0][0])

    def test_server_passes_max_entries(self):
        job = self.run_job(self.submit())
        with open(self.store.path(job['id'], 'project', 'logs', 'args.json')) as f:
            self.assertNotIn('--max-entries', json.load(f))
        self.store.max_entries = 2000
        job = self.run_job(self.submit())
        with open(self.store.path(job['id'], 'project', 'logs', 'args.json')) as f:
            args = json.load(f)
        self.assertEqual(args[args.index('--max-entries') + 1], '2000')

    def test_timeout(self):
        self.store.job_timeout = 0.5
        start = time.time()
        job = self.run_job(self.submit('slow'))
        self.assertLess(time.time() - start, 20)
        self.assertEqual(job['state'], 'failed')
        self.assertIn('stopped after 0.000138889 hours', job['error'])
        self.assertIsNone(self.store.current)
        self.store.job_timeout = None
        self.assertEqual(self.run_job(self.submit())['state'], 'done')

    def test_out_of_memory_message(self):
        p = srv.pipeline.Pipeline('kw', os.path.join(self.tmp, 'proj'), os.path.join(self.tmp, 'seq.fasta'))
        os.makedirs(p.logdir)
        with self.assertRaisesRegex(srv.pipeline.StepFailed, 'ran out of memory'):
            p.run('chainid', [sys.executable, '-c', 'import os, signal; os.kill(os.getpid(), signal.SIGKILL)'], cwd=p.projdir)

    def test_max_models(self):
        self.assertIsNone(srv.clean_max_models(''))
        self.assertEqual(srv.clean_max_models('', 50), 50)
        self.assertEqual(srv.clean_max_models('20', 50), 20)
        with self.assertRaisesRegex(srv.InputError, 'between 1 and 50 .or blank for the server limit, 50'):
            srv.clean_max_models('51', 50)
        self.assertEqual(srv.clean_max_models('1000'), 1000)


class TestLimitsHTTP(TestHTTP):
    def test_limits(self):
        self.store.max_entries, self.store.job_timeout = 2000, 4 * 3600
        handler = type('H', (srv.Handler,), {'store': self.store, 'max_csm': 50, 'log_message': lambda *a: None})
        self.httpd = srv.ThreadingHTTPServer(('127.0.0.1', 0), handler)
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.addCleanup(self.httpd.server_close)
        self.addCleanup(self.httpd.shutdown)
        self.url = 'http://127.0.0.1:{0}'.format(self.httpd.server_port)
        config = json.loads(self.get('/api/config')[2])
        self.assertEqual((config['max_entries'], config['max_csm'], config['job_timeout_hours']), (2000, 50, 4))
        status, job = self.post_form({'keyword': 'subtilisin', 'csm': 'on', 'max_models': ''})
        self.assertEqual((status, job['max_models']), (201, 50))
        status, err = self.post_form({'keyword': 'subtilisin', 'csm': 'on', 'max_models': '200'})
        self.assertEqual(status, 400)
        self.assertIn('between 1 and 50', err['error'])
        self.assertIn('limits-note', self.get('/')[2].decode())


# -- Dataset summary and structural analysis jobs (DEC2026) -------------------------------------
class TestAnalysisJobs(ServerTestCase):
    SETTINGS = {'chains': ['A'], 'pca': 'superpose', 'exclude': [], 'rigid_cutoff': None, 'skip_rigid': False,
                'eps': None, 'min_samples': None, 'n_pcs': None, 'redo_summary': False}

    def curation(self, keyword='subtilisin carlsberg'):
        return self.run_job(self.submit(keyword))

    def analyse(self, source, run=True, email=None, **settings):
        plan = self.store.analysis_plan(source['number'], settings.get('chains', ['A']))
        self.assertNotIn('error', plan, plan.get('error'))
        job = self.store.create_analysis(plan, dict(self.SETTINGS, **settings), email)
        return self.run_job(job) if run else job

    def args(self, job):
        with open(self.store.path(job['id'], 'project', 'logs', 'args.json')) as f:
            return json.load(f)

    def test_analysis_of_a_curation(self):
        curation = self.curation()
        status = self.store.status(curation['id'])
        self.assertTrue(status['can_analyze'] and status['summary_ok'])
        plan = self.store.analysis_plan(curation['number'].lower(), ['A'])
        self.assertEqual((plan['curation'], plan['source_analysis'], plan['summary_ok']), (curation['id'], None, True))
        self.assertEqual(plan['expires'], self.store.get(curation['id'])['expires'])
        job = self.analyse(curation, chains=['A', 'Ab'], pca='distance', exclude=['1xyz'], rigid_cutoff=0.6, n_pcs=4)
        self.assertEqual(job['state'], 'done')
        self.assertNotEqual(job['id'], curation['id'])
        args = self.args(job)
        self.assertEqual(args[0], '_analysis')
        for option, value in (('--chains', 'A,Ab'), ('--pca', 'distance'), ('--rigid-cutoff', '0.6'), ('--n-pcs', '4'),
                              ('--name', 'subtilisin_carlsberg')):
            self.assertEqual(args[args.index(option) + 1], value)
        for option in ('--eps', '--min-samples', '--skip-rigid', '--redo-summary', '--reuse-points'):
            self.assertNotIn(option, args)
        with open(args[args.index('--exclude-file') + 1]) as f:
            self.assertEqual(f.read(), '1xyz\n')
        # The bank and the Domain table of the curation, by hard links
        bank = os.path.join('standard_ResidueID_bank', 'pdb_00001abc+01.cif')
        self.assertEqual(os.stat(self.store.path(job['id'], bank)).st_ino,
                         os.stat(self.store.path(curation['id'], 'project', bank)).st_ino)
        self.assertEqual(args[args.index('--labels') + 1], self.store.path(job['id'], 'inputs', 'domains.csv'))
        # Deleted with the curation; the curation is not changed
        self.assertEqual(job['expires'], self.store.get(curation['id'])['expires'])
        self.assertEqual(self.store.get(curation['id'])['state'], 'done')
        status = self.store.status(job['id'])
        self.assertEqual((status['kind'], status['curation_number'], status['can_rerun'], status['can_analyze']),
                         ('analysis', curation['number'], True, False))
        for key in ('curation', 'source_analysis', 'expires_at_most', 'parent'):
            self.assertNotIn(key, status)
        self.assertEqual([s['key'] for s in status['steps']], ['summary', 'common', 'zip'])
        self.assertTrue(status['zip_ready'])
        self.assertTrue(status['zip_name'].startswith('CIFcurator_analysis_subtilisin_carlsberg_A_Ab_'))
        deleted = self.store.delete_expired(now=job['expires'] + 1)
        self.assertEqual(sorted(deleted), sorted([curation['id'], job['id']]))

    def test_not_run_when_curation_expired_in_queue(self):
        curation = self.curation()
        job = self.analyse(curation, run=False)
        self.store.update(job['id'], expires_at_most=time.time() - 1)  # the curation expired while the analysis waited
        job = self.run_job(job)
        self.assertEqual(job['state'], 'failed')
        self.assertIn('The curation job that this analysis uses has expired', job['error'])
        self.assertFalse(os.path.exists(self.store.path(job['id'], 'pipeline.log')))
        # Not expired yet: runs as usual
        job = self.analyse(curation)
        self.assertEqual(job['state'], 'done')

    def test_chains_checked_against_the_bank(self):
        curation = self.curation()
        plan = self.store.analysis_plan(curation['number'], ['B', 'a'])
        self.assertIn('Chains B, a are not in this bank', plan['error'])
        self.assertIn('A (2 of 2 structures), Ab (1 of 2 structures)', plan['error'])
        self.assertNotIn('error', self.store.analysis_plan(curation['number'], ['Ab']))
        # A curation from before the chains were counted: the analysis itself reports an unknown chain
        os.remove(self.store.path(curation['id'], 'project', 'logs', 'bank_chains.json'))
        self.assertNotIn('error', self.store.analysis_plan(curation['number'], ['B']))
        job = self.analyse(curation, chains=['X9'])
        self.assertEqual(job['state'], 'failed')
        self.assertIn('chain X9', job['error'])

    def test_clean_chains(self):
        # DEC2026 (PR #244 review 2): the chain IDs Step 3 accepts (letters and digits, any length), duplicates
        # removed, and a long list rejected at the first chain over the limit
        self.assertEqual(srv.clean_chains(' A, Ab;A  HeavyChainb '), ['A', 'Ab', 'HeavyChainb'])
        with self.assertRaisesRegex(srv.InputError, 'only letters and digits'):
            srv.clean_chains('A,B-1')
        with self.assertRaisesRegex(srv.InputError, "'xxxxxxxxxxxxxxxxxxxx...'"):
            srv.clean_chains('x' * 1000 + '_')
        self.assertEqual(len(srv.clean_chains(','.join(['C{0}'.format(i % 20) for i in range(1000)]))), 20)
        with self.assertRaisesRegex(srv.InputError, 'At most 20 chains'):
            srv.clean_chains(','.join('C{0}'.format(i) for i in range(21)))
        start = time.time()
        with self.assertRaisesRegex(srv.InputError, 'At most 20 chains'):
            srv.clean_chains(' '.join('C{0}'.format(i) for i in range(2000000)))  # about 18 MB, as a form allows
        self.assertLess(time.time() - start, 5)
        curation = self.curation()
        plan = self.store.analysis_plan(curation['number'], ['HeavyChain' * 10])
        self.assertIn('Chain HeavyChainHeavyChain... is not in this bank', plan['error'])

    def test_only_successful_curations(self):
        failed = self.curation('fail')
        self.assertFalse(self.store.status(failed['id'])['can_analyze'])
        self.assertIn('finished successfully', self.store.analysis_plan(failed['number'], ['A'])['error'])
        queued = self.submit()
        self.assertIn('finished successfully', self.store.analysis_plan(queued['number'], ['A'])['error'])
        self.assertIn('no job with the number', self.store.analysis_plan('K7QF-2M9X-HT4P-WN8D', ['A'])['error'])
        done = self.curation()
        self.assertIn('expired', self.store.analysis_plan(done['number'], ['A'], now=done['expires'] + 1)['error'])
        # A curation is not rerun from an analysis job
        analysis = self.analyse(done)
        plan = self.store.rerun_plan(analysis['number'], 'subtilisin carlsberg', 80)
        self.assertIn('is a structural analysis', plan['error'])

    def test_summary_warning(self):
        curation = self.curation('nosummary')
        self.assertEqual(curation['state'], 'done')
        status = self.store.status(curation['id'])
        self.assertTrue(status['can_analyze'])
        self.assertFalse(status['summary_ok'])
        self.assertFalse(self.store.analysis_plan(curation['number'], ['A'])['summary_ok'])
        job = self.analyse(curation, redo_summary=True)
        args = self.args(job)
        self.assertIn('--redo-summary', args)
        self.assertNotIn('--labels', args)  # no Domain table from the curation

    def test_change_and_rerun_an_analysis(self):
        curation = self.curation()
        first = self.analyse(curation)
        plan = self.store.analysis_plan(first['number'], ['A'])
        self.assertEqual((plan['curation'], plan['source_analysis']), (curation['id'], first['id']))
        self.assertIn('reused', plan['message'])
        second = self.analyse(first, exclude=['pdb_00008ewg+01'])
        args = self.args(second)
        self.assertEqual(args[args.index('--reuse-points') + 1],
                         self.store.path(first['id'], 'project', 'analysis', 'points'))
        self.assertEqual(args[args.index('--points-bank') + 1], self.store.path(first['id'], 'standard_ResidueID_bank'))
        self.assertEqual(self.store.status(second['id'])['curation_number'], curation['number'])
        self.assertEqual(second['expires'], self.store.get(curation['id'])['expires'])
        self.assertEqual(self.store.get(first['id'])['state'], 'done')  # the first analysis is kept

    def test_warning_when_close(self):
        curation = self.curation()
        plan = self.store.analysis_plan(curation['number'], ['A'], now=curation['expires'] - 3600)
        self.assertIn('Download them before then', plan['warning'])
        self.assertNotIn('warning', self.store.analysis_plan(curation['number'], ['A']))

    def test_email(self):
        curation = self.curation()
        job = self.analyse(curation, email=ADDRESS, chains=['A', 'Ab'])
        msg = FakeSMTP.sent[-1]
        self.assertEqual(msg['Subject'], 'CIFcurator analysis {0} finished: subtilisin carlsberg, chain A,Ab'.format(
            job['number']))
        body = msg.get_content()
        for text in ('Analysis job number: ' + job['number'], 'Curation job number: ' + curation['number'],
                     '?job=' + job['number'], 'when the curation job they analyse is deleted'):
            self.assertIn(text, body)
        self.assertFalse(os.path.exists(self.store.notify_path(job['id'])))
        # A failed analysis (chain X9 fails in the fake pipeline; the chain check needs the chain count, removed here)
        os.remove(self.store.path(curation['id'], 'project', 'logs', 'bank_chains.json'))
        failed = self.analyse(curation, email=ADDRESS, chains=['X9'])
        self.assertIn('failed', FakeSMTP.sent[-1]['Subject'])
        self.assertEqual(failed['state'], 'failed')

    def test_clean_settings(self):
        form = {'chains': 'A, Ab A', 'pca': 'Distance', 'exclude': '1abc\npdb_00002xyz+01', 'rigid_cutoff': '0.6',
                'skip_rigid': 'on', 'eps': '', 'min_samples': '3', 'n_pcs': '', 'redo_summary': ''}
        settings = srv.clean_analysis_settings(lambda name: form.get(name, ''))
        self.assertEqual(settings, {'chains': ['A', 'Ab'], 'pca': 'distance', 'exclude': ['1abc', 'pdb_00002xyz+01'],
                                    'rigid_cutoff': 0.6, 'skip_rigid': True, 'eps': None, 'min_samples': 3, 'n_pcs': None,
                                    'redo_summary': False})
        for field, value, message in (('chains', '', 'give the chain'), ('chains', 'A;rm -rf', 'letters and digits'),
                                      ('chains', ','.join('C{0}'.format(i) for i in range(21)), 'At most 20'),
                                      ('pca', 'cartesian', 'superpose or distance'),
                                      ('rigid_cutoff', '0', 'more than 0'), ('rigid_cutoff', 'nan', 'more than 0'),
                                      ('rigid_cutoff', 'x', 'a number'), ('n_pcs', '1', 'at least 2'),
                                      ('min_samples', '2.5', 'whole number'), ('eps', '-1', 'more than 0'),
                                      ('exclude', 'a/b', 'not names')):
            bad = dict(form, **{field: value})
            with self.assertRaises(srv.InputError) as ctx:
                srv.clean_analysis_settings(lambda name: bad.get(name, ''))
            self.assertIn(message, str(ctx.exception), (field, value))


class TestAnalysisHTTP(ServerTestCase):
    start, get, post_form = TestHTTP.start, TestHTTP.get, TestHTTP.post_form

    def test_analysis(self):
        self.start()
        curation = self.run_job(self.submit())
        form = {'source': curation['number'], 'chains': 'A', 'pca': 'superpose'}
        status, plan = self.post_form(dict(form, chains=''), '/api/analysis-plan')
        self.assertEqual((status, plan['error'], plan['summary_ok']), (200, None, True))
        self.assertNotIn(curation['id'], json.dumps({k: v for k, v in plan.items() if k != 'message'}))
        status, plan = self.post_form(dict(form, chains='Z'), '/api/analysis-plan')
        self.assertIn('not in this bank', plan['error'])
        status, plan = self.post_form(dict(form, chains='A b!'), '/api/analysis-plan')
        self.assertIn('letters and digits', plan['error'])
        self.assertEqual(len(self.store.list()), 1)  # nothing created
        status, job = self.post_form(dict(form, pca=''), '/api/analyses')
        self.assertEqual(status, 400)
        status, job = self.post_form(dict(form, chains='Z'), '/api/analyses')
        self.assertEqual(status, 400)
        status, job = self.post_form(dict(form, email='not an address'), '/api/analyses')
        self.assertEqual(status, 400)
        status, job = self.post_form(form, '/api/analyses')
        self.assertEqual((status, job['kind'], job['chains'], job['pca']), (201, 'analysis', ['A'], 'superpose'))
        self.assertEqual(job['curation_number'], curation['number'])
        self.assertNotIn('source_analysis', job)
        self.run_job(job)
        code, headers, body = self.get('/api/jobs/{0}/log/common'.format(job['number']))
        self.assertEqual(code, 404)  # the fake pipeline writes no log; the step name is accepted
        self.assertEqual(json.loads(body)['error'], 'This step has no log yet.')
        code, headers, body = self.get('/api/jobs/{0}/download'.format(job['number']))
        self.assertEqual(code, 200)
        self.assertIn('CIFcurator_analysis_', headers['Content-Disposition'])

    def test_page(self):
        self.start()
        page = self.get('/')[2].decode()
        for text in ('id="analyze"', 'id="analysis-form"', 'name="chains"', 'name="pca" value="superpose"',
                     'name="pca" value="distance"', 'name="redo_summary"', 'name="rigid_cutoff"', 'name="skip_rigid"',
                     'name="eps"', 'name="min_samples"', 'name="n_pcs"', '/api/analyses', '/api/analysis-plan',
                     'One chain at a time is recommended', 'about 0.6 Å', 'common_set_outliers.csv', '.warning {'):
            self.assertIn(text, page)


class TestSummaryStep(unittest.TestCase):
    """The dataset summary at the end of a curation never fails it; the chains of the bank are counted."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc-summary-test-')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def pipeline_with_summary_script(self, code):
        script = os.path.join(self.tmp, 'fake_analysis.py')
        with open(script, 'w') as f:
            f.write(code)
        patcher = mock.patch.object(srv.pipeline, 'ANALYSIS_SCRIPT', script)
        patcher.start()
        self.addCleanup(patcher.stop)
        projdir = tempfile.mkdtemp(dir=self.tmp)
        p = srv.pipeline.Pipeline('Triosephosphate isomerase!', projdir, os.path.join(self.tmp, 'seq.fasta'))
        for key in ('download', 'exclude_structures', 'molid', 'chainid', 'residueid'):
            setattr(p, key, lambda: None)
        p.run_all()
        return p

    def test_done(self):
        p = self.pipeline_with_summary_script(textwrap.dedent("""
            import os, sys
            out = sys.argv[3]
            os.makedirs(out, exist_ok=True)
            open(os.path.join(out, sys.argv[sys.argv.index('--name') + 1] + '_domains.csv'), 'w').close()
            print(' '.join(sys.argv[1:]))
        """))
        self.assertEqual(p.status['summary']['state'], 'done')
        with open(os.path.join(p.logdir, 'summary.log')) as f:
            log = f.read()
        self.assertIn('summary standard_ResidueID_bank summary --name Triosephosphate_isomerase --overwrite', log)
        self.assertTrue(os.path.isfile(os.path.join(p.projdir, 'summary', 'Triosephosphate_isomerase_domains.csv')))

    def test_failure_is_a_warning(self):
        p = self.pipeline_with_summary_script('import sys\nsys.exit("no internet")\n')
        self.assertEqual(p.status['summary']['state'], 'warning')
        self.assertIn('could not be made', p.status['summary']['summary'])
        self.assertEqual(p.status['zip']['state'], 'skipped')  # the run went on

    def test_api_errors_are_a_warning(self):
        p = self.pipeline_with_summary_script(
            'print("WARNING: the RCSB PDB Data API {0} of 100 entries")\n'.format(srv.pipeline.SUMMARY_API_ERROR))
        self.assertEqual(p.status['summary']['state'], 'warning')
        self.assertIn('answered with errors', p.status['summary']['summary'])

    def test_bank_chains(self):
        bank = os.path.join(self.tmp, 'bank')
        os.makedirs(bank)
        header = ('data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n'
                  '_atom_site.label_seq_id\n_atom_site.auth_asym_id\n_atom_site.pdbx_PDB_model_num\n')
        rows = {'a.cif': ['ATOM 1 CA 1 A 1', 'ATOM 2 "C1\'" 1 GCb 1', 'HETATM 3 CA . Z 1', 'ATOM 4 CA 1 Q 2'],
                'b.cif': ['ATOM 1 CA 1 A 1', "ATOM 2 'O5'' 2 Ab 1"]}
        for name, lines in rows.items():
            with open(os.path.join(bank, name), 'w') as f:
                f.write(header + '\n'.join(lines) + '\n#\n_other.item 1\n')
        self.assertEqual(srv.pipeline.polymer_chains(os.path.join(bank, 'a.cif')), {'A', 'GCb'})
        path = os.path.join(self.tmp, 'bank_chains.json')
        srv.pipeline.write_bank_chains(bank, path)
        with open(path) as f:
            self.assertEqual(json.load(f), {'structures': 2, 'chains': {'A': 2, 'Ab': 1, 'GCb': 1}})


class TestAnalysisRun(unittest.TestCase):
    """pipeline.py _analysis: relative paths (no job number in the zip) and the points reused from an earlier analysis."""

    NUMBER = 'K7QF2M9XHT4PWN8D'

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='cifc-analysisrun-test-')
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.job = os.path.join(self.tmp, 'jobs', self.NUMBER)
        for path in ('standard_ResidueID_bank/a.cif', 'inputs/excluded_structures.txt', 'inputs/domains.csv'):
            os.makedirs(os.path.dirname(os.path.join(self.job, path)), exist_ok=True)
            open(os.path.join(self.job, path), 'w').close()

    def make(self, **kw):
        args = dict(exclude_file=os.path.join(self.job, 'inputs', 'excluded_structures.txt'), rigid_cutoff=0.6,
                    skip_rigid=True, eps=1.5, min_samples=3, n_pcs=4, labels=os.path.join(self.job, 'inputs', 'domains.csv'))
        args.update(kw)
        return srv.pipeline.AnalysisRun(os.path.join(self.job, 'project'), os.path.join(self.job, 'standard_ResidueID_bank'),
                                        ['A', 'Ab'], 'distance', 'TIM', **args)

    def test_relative_paths(self):
        run = self.make(redo_summary=True)
        calls = []
        run.run = lambda key, cmd, cwd, answers=None, append=False: calls.append((key, cmd, cwd))
        run.run_all(zip_path=os.path.join(self.job, 'result.zip'))
        self.assertEqual([c[0] for c in calls], ['summary', 'common'])
        for key, cmd, cwd in calls:
            args = cmd[2:]
            self.assertNotIn(self.NUMBER, ' '.join(args))
            self.assertFalse([a for a in args if os.path.isabs(a)], cmd)
            self.assertEqual(os.path.realpath(cwd), os.path.realpath(run.projdir))
        common = calls[1][1][2:]
        self.assertEqual(common[:3], ['common', '../standard_ResidueID_bank', 'analysis'])
        for option, value in (('--pca', 'distance'), ('--chains', 'A,Ab'), ('--exclude', '../inputs/excluded_structures.txt'),
                              ('--rigid-cutoff', '0.6'), ('--eps', '1.5'), ('--min-samples', '3'), ('--n-pcs', '4'),
                              ('--labels', '../inputs/domains.csv'), ('--color-by', 'Domain')):
            self.assertEqual(common[common.index(option) + 1], value)
        self.assertIn('--skip-rigid', common)
        self.assertEqual(calls[0][1][2:], ['summary', '../standard_ResidueID_bank', 'summary', '--name', 'TIM', '--overwrite'])
        with open(os.path.join(run.logdir, 'parameters.json')) as f:
            text = f.read()
        self.assertNotIn(self.NUMBER, text)
        self.assertEqual([run.status[k]['state'] for k in ('summary', 'common', 'zip')], ['done', 'done', 'done'])
        self.assertTrue(os.path.isfile(os.path.join(self.job, 'result.zip')))

    def test_failed_analysis(self):
        run = self.make()

        def fail(key, cmd, cwd, answers=None, append=False):
            raise srv.pipeline.StepFailed('only 0 structures contain chain A')
        run.run = fail
        with self.assertRaises(srv.pipeline.StepFailed):
            run.run_all(zip_path=os.path.join(self.job, 'result.zip'))
        self.assertEqual([run.status[k]['state'] for k in ('summary', 'common', 'zip')], ['skipped', 'failed', 'done'])
        with open(os.path.join(run.logdir, 'error.txt')) as f:
            self.assertIn('chain A', f.read())

    def test_points_reused(self):
        # The names of the points files are those of analysiscommonutils (test_analysis.py checks points_bank_tag)
        tag = lambda path: __import__('hashlib').sha256(os.path.realpath(path).encode('utf-8')).hexdigest()[:16]
        old_bank = os.path.join(self.tmp, 'jobs', 'OLD', 'standard_ResidueID_bank')
        points = os.path.join(self.tmp, 'jobs', 'OLD', 'project', 'analysis', 'points')
        os.makedirs(old_bank)
        os.makedirs(points)
        names = ['pdb_00001abc+01.{0}.c0ffee.v1.points.tsv'.format(tag(old_bank)),
                 'my.model.{0}.c0ffee.v1.points.tsv'.format(tag(old_bank)),
                 'pdb_00002xyz+01.0123456789abcdef.c0ffee.v1.points.tsv',  # of another bank: not reused
                 'notes.txt']
        for name in names:
            with open(os.path.join(points, name), 'w') as f:
                f.write(name)
        run = self.make(reuse_points=points, points_bank=old_bank)
        fake = type(sys)('CIFcurator.analysiscommonutils')
        fake.points_bank_tag = tag
        with mock.patch.dict(sys.modules, {'CIFcurator': type(sys)('CIFcurator'), 'CIFcurator.analysiscommonutils': fake}):
            self.assertEqual(run.link_points(), 2)
        new = tag(os.path.join(self.job, 'standard_ResidueID_bank'))
        linked = sorted(os.listdir(os.path.join(run.projdir, 'analysis', 'points')))
        self.assertEqual(linked, sorted(['pdb_00001abc+01.{0}.c0ffee.v1.points.tsv'.format(new),
                                         'my.model.{0}.c0ffee.v1.points.tsv'.format(new)]))
        self.assertEqual(os.stat(os.path.join(run.projdir, 'analysis', 'points', linked[-1])).st_ino,
                         os.stat(os.path.join(points, names[0])).st_ino)


if __name__ == '__main__':
    unittest.main()
